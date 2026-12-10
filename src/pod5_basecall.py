"""Raw DNA simplex caller used by cuda-demux --nanopore --model.

The neural network runs on CUDA. The bounded-window CRF traceback runs on the
host. The archive digest identifies both the weights and their configuration.
"""
import hashlib
import io
import math
import os
import sys
import tempfile
import zipfile
from collections import OrderedDict
from pathlib import Path

try:
    import numpy as np
    import pod5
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
STATES = np.arange(256)
BASES = np.arange(4)
# Scores are indexed by (destination 4-mer, base dropped from the source).
PREV = STATES[:, None] // 4 + 64 * BASES
NEXT = (STATES[:, None] % 64) * 4 + BASES
DROPPED = STATES[:, None] // 64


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


def decode(scores, begin, end):
    """Max-score CRF path with free initial state and a +2 stay transition."""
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

    # Suffix probabilities let us estimate the relative confidence of each
    # emitted base conditioned on stepping from the traced predecessor.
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


@torch.inference_mode()
def call_read(read, net, device, stride, config):
    signal = read.signal_pa
    if not len(signal):
        return "", ""
    if not np.isfinite(signal).all():
        raise ValueError(f"Missing or invalid calibrated signal for read {read.read_id}")
    if "standardisation" in config:
        shift = config["standardisation"]["mean"]
        scale = config["standardisation"]["stdev"]
    else:
        low, high = np.quantile(signal, [0.2, 0.9])
        shift, scale = max(10.0, 0.51 * (low + high)), max(1.0, 0.53 * (high - low))
    # Each frame belongs to exactly one core. Neighboring windows supply
    # recurrent context without duplicating or dropping bases at a seam.
    core, context = 1500 * stride, 100 * stride
    seq, qual = [], []
    for start in range(0, len(signal), core):
        stop = min(start + core, len(signal))
        left, right = max(0, start - context), min(len(signal), stop + context)
        window = np.asarray((signal[left:right] - shift) / scale, dtype=np.float32)
        x = torch.from_numpy(window).to(device=device, dtype=torch.float16)
        scores = net(x.view(1, 1, -1)).float().cpu().numpy().reshape(-1, 256, 4)
        part, quality = decode(scores, (start - left) // stride, (stop - left + stride - 1) // stride)
        seq.append(part)
        qual.append(quality)
    return "".join(seq), "".join(qual)


def check_chemistry(info, rate):
    kit = info.sequencing_kit.upper().replace("_", "-")
    flowcell = info.flow_cell_product_code.upper()
    speed = info.context_tags.get("selected_speed_bases_per_second", "")
    if (info.sample_rate != rate or not flowcell.startswith(("FLO-MIN114", "FLO-PRO114", "FLO-FLG114"))
            or "114" not in kit or "260" in kit or (speed and speed != "400")):
        raise ValueError(f"Unsupported POD5 chemistry for {rate} Hz DNA 400 bps model: "
                         f"{flowcell}, {kit}, {info.sample_rate} Hz, speed {speed or 'unspecified'}")


def main(path, model, device_number):
    path = Path(path)
    if path.is_dir():
        files = sorted(p for p in path.rglob("*.pod5") if p.is_file())
    else:
        files = [path]
    if not files:
        raise ValueError(f"No POD5 files in {path}")
    device = torch.device("cuda", int(device_number))
    net, name, rate, stride, config = load_model(model, device)
    reads = skipped = 0
    for filename in files:
        with pod5.Reader(filename) as stream:
            for read in stream.reads():
                check_chemistry(read.run_info, rate)
                seq, q = call_read(read, net, device, stride, config)
                if not seq:
                    skipped += 1
                    continue
                print(f"@{read.read_id} runid={read.run_info.acquisition_id} "
                      f"ch={read.pore.channel} basecall_model={name}\n{seq}\n+\n{q}")
                reads += 1
    if skipped:
        print(f"POD5 reads without called bases: {skipped}", file=sys.stderr)
    if not reads:
        raise ValueError("No callable signal reads in POD5 input")
    sys.stdout.flush()


if __name__ == "__main__":
    try:
        path, model, device = sys.argv[1:]
        path, model = Path(path).resolve(), Path(model).resolve()
        # lib_pod5 migrates older input schemas in scratch files under cwd.
        with tempfile.TemporaryDirectory(prefix="cuda-demux-pod5-") as scratch:
            os.chdir(scratch)
            main(path, model, device)
    except Exception as exc:
        sys.exit(f"POD5 basecaller: {exc}")
