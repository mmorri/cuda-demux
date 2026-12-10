"""Check the batched POD5 caller against one-window references. Needs no model files.

1. decode() must emit the same bases as the one-window NumPy traceback that
   it replaced, for windows of unequal length sharing a batch. Qualities may
   differ by one where the estimate sits on a rounding boundary.
2. encode() must give every window of a padded batch the scores that the
   network gives that window alone.
3. Quality strings: the cap at Q40, and the calibration tables.

Runs on the CPU in a few seconds. Pass --device cuda:0 to repeat it on a GPU.
"""
import argparse
import importlib.util
import math
import sys
from pathlib import Path

if "--allow-missing-deps" in sys.argv:
    missing = [name for name in ("numpy", "torch") if importlib.util.find_spec(name) is None]
    if missing:
        print("Skipping POD5 decoder test. Missing " + ", ".join(missing))
        sys.exit(77)

import numpy as np
import torch

spec = importlib.util.spec_from_file_location(
    "pod5_basecall", Path(__file__).resolve().parents[1] / "src" / "pod5_basecall.py")
caller = importlib.util.module_from_spec(spec)
spec.loader.exec_module(caller)

STATES = np.arange(256)
BASES = np.arange(4)
PREV = STATES[:, None] // 4 + 64 * BASES
NEXT = (STATES[:, None] % 64) * 4 + BASES
DROPPED = STATES[:, None] // 64


def reference_decode(scores, begin, end):
    """The traceback for one window (T, 256, 4), as first published."""
    n = len(scores)
    moves = np.empty((n, 256), dtype=np.uint8)
    best = np.zeros(256, dtype=np.float32)
    for t, frame in enumerate(scores):
        steps = best[PREV] + frame
        dropped = steps.argmax(axis=1)
        step = steps[STATES, dropped]
        stay = best + 2.0
        moves[t] = np.where(step > stay, dropped + 1, 0)
        best = np.maximum(stay, step)
        best -= best.max()
    state = best.argmax()
    suffix = np.zeros(256, dtype=np.float32)
    sequence, quality = [], []
    for t in range(n - 1, -1, -1):
        transition = int(moves[t, state])
        outgoing = scores[t][NEXT, DROPPED] + suffix[NEXT]
        if transition:
            emitted = state % 4
            state = PREV[state, transition - 1]
            if begin <= t < end:
                alternatives = outgoing[state]
                weights = np.exp(alternatives - alternatives.max())
                error = 1.0 - float(weights[emitted] / weights.sum())
                q = round(-10 * math.log10(max(error, 1e-4)))
                sequence.append("ACGT"[emitted])
                quality.append(chr(33 + min(40, q)))
        suffix = np.logaddexp(suffix + 2.0, np.logaddexp.reduce(outgoing, axis=1))
        suffix -= suffix.max()
    return "".join(sequence[::-1]), "".join(quality[::-1])


def check_decode(device, rng, native=None):
    windows = bases = quality_differences = 0
    for trial in range(4):
        count, frames = 6, 300
        scores = rng.normal(0, 3, size=(frames, count, 1024)).astype(np.float32)
        if trial % 2:  # the published models clamp their scores, which makes ties
            scores = np.clip(np.round(scores), -5, 5)
        lengths = rng.integers(1, frames + 1, size=count)
        lengths[0] = frames
        begin = np.array([rng.integers(0, size) for size in lengths])
        end = np.array([rng.integers(first, size + 1) for first, size in zip(begin, lengths)])
        if native:
            scores = scores.astype(np.float16)
        traceback = native or caller.decode
        calls = traceback(torch.from_numpy(scores).to(device), torch.from_numpy(lengths).to(device),
                              torch.from_numpy(begin).to(device), torch.from_numpy(end).to(device))
        for n, call in enumerate(calls):
            sequence, quality = caller.fastq_strings(*call)
            want_sequence, want_quality = reference_decode(
                scores[:lengths[n], n].astype(np.float32).reshape(-1, 256, 4), int(begin[n]), int(end[n]))
            assert sequence == want_sequence, f"bases differ in trial {trial}, window {n}"
            steps = [abs(ord(a) - ord(b)) for a, b in zip(quality, want_quality)]
            assert max(steps, default=0) <= 1, f"quality differs by more than one in trial {trial}, window {n}"
            quality_differences += sum(steps)
            bases += len(sequence)
            windows += 1
    assert bases > 1000
    assert quality_differences <= bases // 200, f"{quality_differences} of {bases} qualities differ"
    print(f"decode: {windows} windows, {bases} bases identical, {quality_differences} qualities differ by one")


def model(stride, clamps, linear):
    sublayers = []
    for insize, size, winlen, step, activation in ((1, 4, 5, 1, "swish"), (4, 4, 5, 1, "swish"),
                                                    (4, 8, 19, stride, "swish" if clamps else "tanh")):
        sublayers.append({"type": "convolution", "insize": insize, "size": size, "winlen": winlen,
                          "stride": step, "padding": winlen // 2, "activation": activation})
        if clamps:
            sublayers.append({"type": "clamp", "min": -0.5, "max": 3.5})
    sublayers.append({"type": "permute"})
    sublayers += [{"type": "lstm", "insize": 8, "size": 8, "reverse": layer % 2 == 0} for layer in range(5)]
    if linear:
        sublayers.append({"type": "linear", "in_features": 8, "out_features": 6})
    sublayers.append({"type": "linearcrfencoder", "insize": 6 if linear else 8})
    sublayers.append({"type": "clamp", "min": -5.0, "max": 5.0})
    return {"encoder": {"sublayers": sublayers}}


def check_encode(device, rng):
    torch.manual_seed(1)
    for stride, clamps, linear in ((6, False, False), (5, True, True)):
        config = model(stride, clamps, linear)
        net = caller.build_encoder(config).eval()
        for module in net.modules():  # batch statistics that are not the identity
            if isinstance(module, torch.nn.BatchNorm1d):
                module.running_mean.normal_()
                module.running_var.uniform_(0.5, 2.0)
        net = net.to(device)
        sizes = [1, stride - 1, stride, stride + 1, 100, 599, 600, 601, 1234, 1500, 7, 1499]
        signals = [rng.normal(0, 1, size=size).astype(np.float32) for size in sizes]
        host = np.zeros((len(sizes), 1, max(sizes)), dtype=np.float32)
        for n, signal in enumerate(signals):
            host[n, 0, :len(signal)] = signal
        with torch.inference_mode():
            scores, lengths = caller.encode(net, config["encoder"]["sublayers"], torch.from_numpy(host).to(device),
                                            torch.tensor(sizes, device=device))
            worst = 0.0
            for n, signal in enumerate(signals):
                alone = net(torch.from_numpy(signal).to(device).view(1, 1, -1))[:, 0]
                assert int(lengths[n]) == len(alone) == (len(signal) - 1) // stride + 1
                worst = max(worst, float((scores[:len(alone), n] - alone).abs().max()))
        assert worst < 1e-4, f"padded batch changes scores by {worst}"
        print(f"encode: stride {stride}, {len(sizes)} windows of {min(sizes)} to {max(sizes)} samples, "
              f"largest score difference {worst:.1e}")


def check_quality():
    called = np.zeros(5, dtype=np.uint8)
    errors = np.array([0.9, 0.1, 1e-3, 1e-5, 1e-12])
    assert caller.fastq_strings(called, errors)[1] == "".join(chr(33 + q) for q in (0, 10, 30, 40, 40))
    for table in caller.CALIBRATION.values():
        assert list(table) == sorted(table) and table[0] > 0 and table[-1] < 60
        quality = caller.fastq_strings(called, errors, table)[1]
        assert [ord(q) - 33 for q in quality] == [table[0], table[10], table[30], table[50], table[-1]]
    print("quality: capped estimates and calibration tables are consistent")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--allow-missing-deps", action="store_true", help="skip if NumPy or PyTorch is absent")
    parser.add_argument("--device", default="cpu")
    parser.add_argument("--ptx", type=Path, help="test the compiled CUDA traceback from the build")
    args = parser.parse_args()
    device = torch.device(args.device)
    if args.ptx and device.type != 'cuda':
        parser.error('--ptx requires --device cuda:N')
    native = caller.CudaTraceback(args.ptx.read_bytes(), device) if args.ptx else None
    check_decode(device, np.random.default_rng(1), native)
    check_encode(device, np.random.default_rng(2))
    check_quality()
    print("ok")
