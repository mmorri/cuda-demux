"""Raw DNA simplex caller used by cuda-demux --nanopore --model.

The neural network and the bounded-window CRF traceback both run on CUDA, on
batches of windows taken from consecutive reads. Windows of unequal length
share a batch: every layer is told each window's length, so padding never
reaches a real frame. The archive digest identifies both the weights and
their configuration.
"""
import sys

# "python3 -c" puts the caller's working directory first on the import path.
# Drop it, so that a file such as ./tempfile.py there cannot replace a module.
if sys.path and sys.path[0] == "":
    del sys.path[0]

import ctypes
import hashlib
import io
import math
import os
import tempfile
import zipfile
from collections import OrderedDict, deque
from pathlib import Path

try:
    import numpy as np
    import pod5
    from pod5.api_utils import Pod5ApiException
    import torch
    from torch import nn
    try:
        import tomllib
    except ModuleNotFoundError:  # Python 3.10 on JetPack 6
        import tomli as tomllib
except ImportError as exc:
    sys.exit(f"POD5 calling requires pod5, CUDA-enabled PyTorch and a TOML reader: {exc}")


MODEL_RATES = {
    "604c9847371be7be5eaf50d8edf07b8b3ffec3709fbbdfad8e52e78cff803286": 4000,
    "8c9c7f1da3fe09481f2bde3442cba3c550c7bb8d306aa7854b06739c8987de20": 5000,
}
STAY = 2.0  # blank_score of the published CRF models
# Windows decoded together. The traceback costs a fixed time per frame however
# many windows share it, so larger is faster. Half-precision scores take 2 KiB
# per frame and window: about 3.5 MiB per full window.
DEFAULT_BATCH = 512
# Windows per encoder pass. Larger passes were no faster on Orin and need more memory.
ENCODE_BATCH = 128
# Phred values observed on Lambda control DNA for each uncapped quality
# estimate of the 5 kHz model, from 0 up; larger estimates use the last entry.
# A called base counts as wrong when it is mismatched or inserted against the
# reference. Fitted on one MinION run and checked on a run from another flow
# cell.
CALIBRATION = {"8c9c7f1da3fe09481f2bde3442cba3c550c7bb8d306aa7854b06739c8987de20": (
    3, 3, 3, 4, 4, 5, 5, 5, 6, 6, 7, 8, 8, 8, 9, 9, 10, 10, 11, 11,
    11, 12, 12, 13, 14, 14, 15, 15, 16, 16, 17, 19, 19, 20, 20, 21, 22, 23, 25, 25,
    26, 26, 28, 28, 29, 30, 30, 30, 31, 32, 33, 33, 33, 33, 35,
)}


class TimeMajor(nn.Module):
    def forward(self, x):
        return x.permute(2, 0, 1).contiguous()


class LSTM(nn.Module):
    def __init__(self, layer):
        super().__init__()
        self.rnn = nn.LSTM(layer["insize"], layer["size"])
        self.reverse = layer["reverse"]

    def forward(self, x):
        if self.reverse:
            x = x.flip((0,))
        x, _ = self.rnn(x)
        return x.flip((0,)) if self.reverse else x


def build_encoder(config):
    layers = []
    for layer in config["encoder"]["sublayers"]:
        kind = layer["type"]
        if kind == "convolution":
            conv = nn.Conv1d(layer["insize"], layer["size"], layer["winlen"],
                             stride=layer["stride"], padding=layer["padding"])
            norm = nn.Sequential(OrderedDict(bn=nn.BatchNorm1d(layer["size"])))
            act = {"tanh": nn.Tanh, "swish": nn.SiLU}[layer["activation"]]()
            module = nn.Sequential(OrderedDict(conv=conv, norm=norm, activation=act))
        elif kind == "clamp":
            module = nn.Hardtanh(layer["min"], layer["max"])
        elif kind == "permute":
            module = TimeMajor()
        elif kind == "lstm":
            module = LSTM(layer)
        elif kind == "linear":
            module = nn.Sequential(OrderedDict(linear=nn.Linear(layer["in_features"], layer["out_features"])))
        elif kind == "linearcrfencoder":
            module = nn.Sequential(OrderedDict(linear=nn.Linear(layer["insize"], 1024, bias=False)))
        else:
            raise ValueError(f"Unknown model layer {kind}")
        layers.append(module)
    return nn.Sequential(OrderedDict(encoder=nn.Sequential(*layers)))


def load_model(path, device):
    with open(path, "rb") as file:
        digest = hashlib.sha256()
        for block in iter(lambda: file.read(1 << 20), b""):
            digest.update(block)
        rate = MODEL_RATES.get(digest.hexdigest())
        if rate is None:
            raise ValueError("Unsupported model archive. Use the Bonito HAC v4.1.0 or v4.3.0 ZIP in the README.")
        with zipfile.ZipFile(file) as archive:
            config_path, = [p for p in archive.namelist() if p.endswith("/config.toml")]
            model_name = config_path.split("/")[0]
            config = tomllib.loads(archive.read(config_path).decode())
            params = torch.load(io.BytesIO(archive.read(f"{model_name}/weights_1.tar")),
                                weights_only=True, map_location="cpu")
    net = build_encoder(config)
    net.load_state_dict(params)
    stride = math.prod(layer["stride"] for layer in config["encoder"]["sublayers"]
                       if layer["type"] == "convolution")
    return net.eval().to(device=device, dtype=torch.float16), model_name, rate, stride, config


def frame_mask(lengths, size):
    return torch.arange(size, device=lengths.device)[None, :] < lengths[:, None]


def encode(net, sublayers, x, lengths):
    """Run a padded batch (N, 1, samples). Returns scores (T, N, 1024) and frame counts.

    Convolutions see zeros past each window's end, as their own padding would
    supply. A reversed LSTM reverses each window within its own length, so the
    padding always follows the signal in time.
    """
    for module, layer in zip(net.encoder, sublayers):
        kind = layer["type"]
        if kind == "convolution":
            x = module(x * frame_mask(lengths, x.shape[2])[:, None, :])
            lengths = (lengths + 2 * layer["padding"] - layer["winlen"]) // layer["stride"] + 1
        elif kind == "lstm" and layer["reverse"]:
            steps = torch.arange(x.shape[0], device=x.device)[:, None]
            order = torch.where(steps < lengths[None, :], lengths[None, :] - 1 - steps, steps)
            order = order[:, :, None].expand(-1, -1, x.shape[2])
            x, _ = module.rnn(x.gather(0, order))
            x = x.gather(0, order)
        elif kind == "lstm":
            x, _ = module.rnn(x)
        else:
            x = module(x)
    return x, lengths


def decode(scores, lengths, begin, end):
    """Max-score CRF path with free initial state and a +2 stay transition.

    scores is (T, N, 1024): per frame and window, 256 destination 4-mers by
    the base dropped from the source. Each window is traced over its own
    length and emits the bases whose step falls in [begin, end). Returns the
    called bases and their error estimates, one pair of arrays per window.
    """
    device = scores.device
    frames, count = scores.shape[:2]
    states = torch.arange(256, device=device)
    bases = torch.arange(4, device=device)
    prev = states[:, None] // 4 + 64 * bases
    succ = (states[:, None] % 64) * 4 + bases
    dropped = (states // 64)[:, None].expand(256, 4)
    rows = torch.arange(count, device=device)

    moves = torch.empty((frames, count, 256), dtype=torch.uint8, device=device)
    best = torch.zeros((count, 256), device=device)
    for t in range(frames):
        step, source = (best[:, prev] + scores[t].float().view(count, 256, 4)).max(dim=2)
        stay = best + STAY
        moves[t] = torch.where(step > stay, source + 1, 0)
        ahead = torch.maximum(stay, step)
        ahead -= ahead.max(dim=1, keepdim=True).values
        best = torch.where((t < lengths)[:, None], ahead, best)

    # Suffix probabilities let us estimate the relative confidence of each
    # emitted base conditioned on stepping from the traced predecessor.
    state = best.argmax(dim=1)
    suffix = torch.zeros((count, 256), device=device)
    emitted = torch.zeros((frames, count), dtype=torch.bool, device=device)
    called = torch.zeros((frames, count), dtype=torch.uint8, device=device)
    errors = torch.zeros((frames, count), device=device)
    for t in range(frames - 1, -1, -1):
        live = t < lengths
        outgoing = scores[t].float().view(count, 256, 4)[:, succ, dropped] + suffix[:, succ]
        transition = moves[t, rows, state].long()
        stepped = (transition > 0) & live
        base = state % 4
        state = torch.where(stepped, prev[state, (transition - 1).clamp(min=0)], state)
        alternatives = outgoing[rows, state]
        weights = torch.exp(alternatives - alternatives.max(dim=1, keepdim=True).values)
        emitted[t] = stepped & (begin <= t) & (t < end)
        called[t] = base
        errors[t] = 1.0 - weights[rows, base] / weights.sum(dim=1)
        behind = torch.logaddexp(suffix + STAY, torch.logsumexp(outgoing, dim=2))
        behind -= behind.max(dim=1, keepdim=True).values
        suffix = torch.where(live[:, None], behind, suffix)

    emitted, called = emitted.cpu().numpy(), called.cpu().numpy()
    errors = errors.cpu().numpy().astype(np.float64)
    return [(called[emitted[:, n], n], errors[emitted[:, n], n]) for n in range(count)]


class CudaTraceback:
    """Load the binary's compiled PTX once in the worker's PyTorch CUDA context."""
    def __init__(self, ptx, device):
        self.driver = ctypes.CDLL("libcuda.so.1")
        ptr = ctypes.c_void_p
        self.driver.cuModuleLoadData.argtypes = [ctypes.POINTER(ptr), ctypes.c_char_p]
        self.driver.cuModuleGetFunction.argtypes = [ctypes.POINTER(ptr), ptr, ctypes.c_char_p]
        self.driver.cuGetErrorString.argtypes = [ctypes.c_int, ctypes.POINTER(ctypes.c_char_p)]
        self.driver.cuLaunchKernel.argtypes = [ptr, *([ctypes.c_uint] * 7), ptr, ctypes.POINTER(ptr), ptr]
        self.module, self.kernel = ptr(), ptr()
        with torch.cuda.device(device):
            # The driver and torch must use the same primary context.
            torch.empty(0, device=device)
            self.device = torch.device("cuda", torch.cuda.current_device())
            self.check(self.driver.cuModuleLoadData(ctypes.byref(self.module), ptx))
            self.check(self.driver.cuModuleGetFunction(ctypes.byref(self.kernel), self.module, b"pod5_traceback"))

    def check(self, status):
        if status:
            message = ctypes.c_char_p()
            self.driver.cuGetErrorString(status, ctypes.byref(message))
            reason = message.value.decode() if message.value else str(status)
            raise RuntimeError(f"CUDA POD5 traceback: {reason}")

    def __call__(self, scores, lengths, begin, end):
        frames, count, width = scores.shape
        device = scores.device
        bounds = (lengths, begin, end)
        if (width != 1024 or scores.dtype != torch.float16 or device != self.device or
                any(t.shape != (count,) or t.device != device or t.dtype != torch.int64 for t in bounds)):
            raise ValueError("Invalid POD5 score tensor or window bounds for the CUDA traceback")
        scores = scores.contiguous()
        lengths, begin, end = (t.contiguous() for t in bounds)
        moves = torch.empty((frames, count, 256), device=device, dtype=torch.uint8)
        calls = torch.full((frames, count), 4, device=device, dtype=torch.uint8)
        errors = torch.empty((frames, count), device=device, dtype=torch.float32)
        buffers = (scores, lengths, begin, end, moves, calls, errors)
        pointers = [ctypes.c_void_p(t.data_ptr()) for t in buffers]
        pointers.insert(1, ctypes.c_int(frames))
        args = (ctypes.c_void_p * len(pointers))(*(ctypes.addressof(p) for p in pointers))
        with torch.cuda.device(device):
            stream = torch.cuda.current_stream(device).cuda_stream
            self.check(self.driver.cuLaunchKernel(self.kernel, count, 1, 1, 256, 1, 1, 0, stream, args, None))
            calls = calls.cpu().numpy()
            errors = errors.cpu().numpy().astype(np.float64)
        result = []
        for n in range(count):
            emitted = calls[:, n] < 4
            result.append((calls[emitted, n], errors[emitted, n]))
        return result


def fastq_strings(called, errors, table=None):
    """Bases and Phred+33 qualities of one window: capped at Q40, or looked up in a calibration table."""
    if table is None:
        q = np.minimum(40, np.rint(-10 * np.log10(np.maximum(errors, 1e-4)))).astype(np.uint8)
    else:
        raw = np.rint(-10 * np.log10(np.maximum(errors, 1e-9))).astype(np.int64)
        q = np.asarray(table, dtype=np.uint8)[np.minimum(raw, len(table) - 1)]
    return np.frombuffer(b"ACGT", dtype=np.uint8)[called].tobytes().decode(), (q + 33).tobytes().decode()


def windows(signal, stride, config):
    """Normalised signal windows of one read, with the frames each one owns."""
    if not len(signal):
        return []
    if "standardisation" in config:
        shift = config["standardisation"]["mean"]
        scale = config["standardisation"]["stdev"]
    else:
        low, high = np.quantile(signal, [0.2, 0.9])
        shift, scale = max(10.0, 0.51 * (low + high)), max(1.0, 0.53 * (high - low))
    # Each frame belongs to exactly one core. Neighboring windows supply
    # recurrent context. Each window still traces its own best path.
    core, context = 1500 * stride, 100 * stride
    parts = []
    for start in range(0, len(signal), core):
        stop = min(start + core, len(signal))
        left, right = max(0, start - context), min(len(signal), stop + context)
        window = np.asarray((signal[left:right] - shift) / scale, dtype=np.float32)
        parts.append((window, (start - left) // stride, (stop - left + stride - 1) // stride))
    return parts


def score_batch(batch, net, device, config):
    """Half-precision scores (T, N, 1024) and frame counts for a list of (window, begin, end)."""
    sizes = [len(window) for window, _, _ in batch]
    scores, lengths = None, []
    for first in range(0, len(batch), ENCODE_BATCH):
        part = batch[first:first + ENCODE_BATCH]
        host = np.zeros((len(part), 1, max(sizes)), dtype=np.float32)
        for n, (window, _, _) in enumerate(part):
            host[n, 0, :len(window)] = window
        x = torch.from_numpy(host).to(device=device, dtype=torch.float16)
        x, frames = encode(net, config["encoder"]["sublayers"], x,
                           torch.tensor(sizes[first:first + ENCODE_BATCH], device=device))
        if scores is None:
            scores = torch.empty((x.shape[0], len(batch), x.shape[2]), dtype=x.dtype, device=device)
        scores[:, first:first + len(part)] = x
        lengths.append(frames)
    return scores, torch.cat(lengths)


@torch.inference_mode()
def call_batch(batch, net, device, config, table=None, traceback=decode):
    """Call a list of (window, begin, end). Returns (sequence, quality) per window."""
    scores, lengths = score_batch(batch, net, device, config)
    begin = torch.tensor([b for _, b, _ in batch], device=device)
    end = torch.tensor([e for _, _, e in batch], device=device)
    return [fastq_strings(*call, table) for call in traceback(scores, lengths, begin, end)]


def out_of_memory(exc):
    # PyTorch on Jetson has no NVML: its out-of-memory report fails there with
    # an "NVML_SUCCESS == r" assertion in place of OutOfMemoryError.
    text = str(exc)
    return (isinstance(exc, getattr(torch.cuda, "OutOfMemoryError", ()))
            or "out of memory" in text.lower() or "NVML_SUCCESS" in text)


def batch_limit():
    text = os.environ.get("CUDA_DEMUX_CALL_BATCH", str(DEFAULT_BATCH))
    if not text.isdigit() or int(text) < 1:
        raise ValueError(f"CUDA_DEMUX_CALL_BATCH must be a positive whole number, not '{text}'")
    return int(text)


def quality_table(model):
    """None for the uncalibrated estimates, or the calibration table of this model archive."""
    choice = os.environ.get("CUDA_DEMUX_CALL_QUALITY", "estimate")
    if choice == "estimate":
        return None
    if choice != "calibrated":
        raise ValueError(f"CUDA_DEMUX_CALL_QUALITY must be 'estimate' or 'calibrated', not '{choice}'")
    with open(model, "rb") as file:
        digest = hashlib.sha256(file.read()).hexdigest()
    if digest not in CALIBRATION:
        raise ValueError("Calibrated qualities are available for the 5 kHz model (HAC v4.3.0) only")
    return CALIBRATION[digest]


class Pod5InputError(Exception):
    """An input error that must stop the run."""


def check_chemistry(info, rate):
    kit = info.sequencing_kit.upper().replace("_", "-")
    flowcell = info.flow_cell_product_code.upper()
    speed = info.context_tags.get("selected_speed_bases_per_second", "")
    if (info.sample_rate != rate or not flowcell.startswith(("FLO-MIN114", "FLO-PRO114", "FLO-FLG114"))
            or "114" not in kit or "260" in kit or (speed and speed != "400")):
        raise Pod5InputError(f"Unsupported POD5 chemistry for {rate} Hz DNA 400 bps model: "
                             f"{flowcell}, {kit}, {info.sample_rate} Hz, speed {speed or 'unspecified'}")


def input_problem(location, exc, strict):
    message = f"Unreadable POD5 {location}: {exc}"
    if strict:
        raise Pod5InputError(message) from exc
    print(message, file=sys.stderr)


def signal_reads(files, rate, strict):
    # Recover only at POD5 read boundaries. Chemistry mismatches raise
    # Pod5InputError, and inference and output run outside this generator.
    bad_files = bad_reads = 0
    for filename in files:
        try:
            with pod5.Reader(filename) as stream:
                checked_info = None
                for ordinal, read in enumerate(stream.reads(), 1):
                    read_id = None
                    try:
                        read_id = read.read_id
                        info, channel = read.run_info, read.pore.channel
                        if checked_info is not info:
                            check_chemistry(info, rate)
                            checked_info = info
                        signal = read.signal_pa
                        if not np.isfinite(signal).all():
                            raise ValueError("non-finite calibrated signal")
                    except (Pod5InputError, MemoryError):
                        raise
                    except Exception as exc:
                        # pod5.Reader raises plain Exception for a missing run-info row.
                        location = f"read {read_id or ordinal} in {filename}"
                        input_problem(location, exc, strict)
                        bad_reads += 1
                        continue
                    yield read_id, info, channel, signal
        except (Pod5ApiException, OSError, RuntimeError, ValueError, LookupError, TypeError) as exc:
            input_problem(f"file {filename}", exc, strict)
            bad_files += 1
    if bad_files or bad_reads:
        print(f"Skipped POD5 input: files={bad_files} reads={bad_reads}", file=sys.stderr)


def main(path, model, device_number, ptx=None):
    path = Path(path)
    if path.is_dir():
        files = sorted(p for p in path.rglob("*.pod5") if p.is_file())
    else:
        files = [path]
    if not files:
        raise ValueError(f"No POD5 files in {path}")
    limit = batch_limit()
    table = quality_table(model)
    device = torch.device("cuda", int(device_number))
    net, name, rate, stride, config = load_model(model, device)
    traceback = decode
    if ptx is not None and torch.cuda.get_device_capability(device) >= (7, 5):
        traceback = CudaTraceback(ptx.encode(), device)
    reads = skipped = 0
    queue, batch = deque(), []  # reads awaiting windows, in input order; windows awaiting the GPU

    def drain(final=False):
        nonlocal reads, skipped, batch, limit
        while len(batch) >= limit or (final and batch):
            head = batch[:limit]
            try:
                calls = call_batch([w[2:] for w in head], net, device, config, table, traceback)
            except RuntimeError as exc:
                if not out_of_memory(exc):
                    raise
                calls = None
            if calls is None:  # retried outside the handler, which keeps the failed tensors alive
                if len(head) == 1:
                    raise RuntimeError("GPU out of memory while calling a single signal window; "
                                       "free GPU memory or select another --device")
                limit = len(head) // 2
                torch.cuda.empty_cache()
                print(f"POD5 basecaller: GPU out of memory with {len(head)} windows per batch; "
                      f"continuing with CUDA_DEMUX_CALL_BATCH={limit}", file=sys.stderr)
                continue
            batch = batch[len(head):]
            for (record, slot, *_), call in zip(head, calls):
                record[1][slot] = call
        while queue and all(part is not None for part in queue[0][1]):
            header, parts = queue.popleft()
            seq = "".join(part[0] for part in parts)
            if not seq:
                skipped += 1
                continue
            sys.stdout.write(f"{header}\n{seq}\n+\n{''.join(part[1] for part in parts)}\n")
            reads += 1

    strict = os.environ.get("CUDA_DEMUX_POD5_STRICT") == "1"
    for read_id, info, channel, signal in signal_reads(files, rate, strict):
        parts = windows(signal, stride, config)
        if not parts:
            skipped += 1
            continue
        record = (f"@{read_id} runid={info.acquisition_id} ch={channel} basecall_model={name}",
                  [None] * len(parts))
        queue.append(record)
        batch.extend((record, slot, *part) for slot, part in enumerate(parts))
        drain()
    drain(final=True)
    if skipped:
        print(f"POD5 reads without called bases: {skipped}", file=sys.stderr)
    if not reads:
        raise ValueError("No callable signal reads in POD5 input")
    sys.stdout.flush()


if __name__ == "__main__":
    try:
        path, model, device, *ptx = sys.argv[1:]
        path, model = Path(path).resolve(), Path(model).resolve()
        # lib_pod5 migrates older input schemas in scratch files under cwd.
        with tempfile.TemporaryDirectory(prefix="cuda-demux-pod5-") as scratch:
            os.chdir(scratch)
            main(path, model, device, *ptx)
    except Exception as exc:
        sys.exit(f"POD5 basecaller: {exc}")
