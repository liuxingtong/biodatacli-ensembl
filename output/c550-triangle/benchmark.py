"""Compare ESMFold2 triangular contractions in a standalone process on C550."""

import argparse
from contextlib import contextmanager
import json
import random
import statistics
import time

import torch
import torch.nn.functional as F
from transformers import EsmFold2Model
from transformers.models.esmfold2.modeling_esmfold2 import (
    EsmFold2LayerNorm,
    EsmFold2TriangleMultiplicativeUpdate,
)
from transformers.models.esmfold2.protein_utils import prepare_protein_features


BASELINE = EsmFold2TriangleMultiplicativeUpdate._triangular_contract


def contract_bmm(module, left, right):
    batch, _, _, channels = left.shape
    if module.flow == "outgoing":
        left = left.permute(0, 3, 1, 2)
        right = right.permute(0, 3, 2, 1)
    else:
        left = left.permute(0, 3, 2, 1)
        right = right.permute(0, 3, 1, 2)
    rows, inner = left.shape[-2:]
    cols = right.shape[-1]

    # Pack each complete operand once, with contiguous reduction axes.
    left = left.contiguous().view(batch * channels, rows, inner)
    right = right.transpose(-1, -2).contiguous().view(batch * channels, cols, inner)
    right = right.transpose(-1, -2)
    result = torch.bmm(left, right)
    return result.view(batch, channels, rows, cols).permute(0, 2, 3, 1).contiguous()


def contract_bmm_chunked(module, left, right):
    batch, _, _, channels = left.shape
    if module.flow == "outgoing":
        left = left.permute(0, 3, 1, 2)
        right = right.permute(0, 3, 1, 2)
    else:
        left = left.permute(0, 3, 2, 1)
        right = right.permute(0, 3, 2, 1)
    rows, inner = left.shape[-2:]
    cols = right.shape[-2]
    chunk = module.chunk_size or rows
    packed_right = right.contiguous().view(batch * channels, cols, inner).transpose(1, 2)
    output = left.new_empty(batch, rows, cols, channels)
    for start in range(0, rows, chunk):
        stop = min(start + chunk, rows)
        packed_left = left[:, :, start:stop].contiguous().view(batch * channels, stop - start, inner)
        block = torch.bmm(packed_left, packed_right)
        output[:, start:stop].copy_(block.view(batch, channels, stop - start, cols).permute(0, 2, 3, 1))
    return output


METHODS = {"einsum": BASELINE, "bmm": contract_bmm, "bmm_chunked": contract_bmm_chunked}


def contract_c550(module, left, right):
    length = left.shape[1]
    # Retain einsum for the short incoming contractions that regressed.
    if length < 100 or (module.flow == "incoming" and length < 350):
        return BASELINE(module, left, right)
    if length <= 100 or (length >= 500 and left.shape[0] == 1 and module.flow == "outgoing"):
        return contract_bmm_chunked(module, left, right)
    return contract_bmm(module, left, right)


def emit(**record):
    print(json.dumps(record), flush=True)


def measure(run, iterations):
    torch.cuda.synchronize()
    start_allocated = torch.cuda.memory_allocated()
    torch.cuda.reset_peak_memory_stats()
    start = time.perf_counter()
    for _ in range(iterations):
        run()
    torch.cuda.synchronize()
    return (time.perf_counter() - start) / iterations, (
        torch.cuda.max_memory_allocated() - start_allocated
    ) / 1024**2


def compare(reference, result):
    reference, result = reference.float(), result.float()
    difference = (reference - result).abs()
    return {
        "finite": bool(torch.isfinite(result).all()),
        "exact": torch.equal(reference, result),
        "max_abs": difference.max().item(),
        "rms": difference.square().mean().sqrt().item(),
        "rel_l2": (torch.linalg.vector_norm(difference) / torch.linalg.vector_norm(reference)).item(),
    }


def operators(args, device):
    from types import SimpleNamespace

    for batch, length in args.shapes:
        # Forward splits these streams from a single interleaved allocation.
        routed = torch.randn(batch, length, length, 512, dtype=torch.bfloat16, device=device)
        left, right = routed.chunk(2, dim=-1)
        for flow in ("outgoing", "incoming"):
            module = SimpleNamespace(flow=flow, chunk_size=64)
            wanted = BASELINE(module, left, right)
            for name, method in METHODS.items():
                if name != "einsum":
                    actual = method(module, left, right)
                    try:
                        emit(event="accuracy", method=name, batch=batch, length=length, flow=flow,
                             **compare(wanted, actual))
                    finally:
                        del actual
            del wanted
            readings = {name: [] for name in METHODS}
            for repeat in range(args.repeats):
                order = list(METHODS)
                if repeat % 2:
                    order.reverse()
                for name in order:
                    fn = METHODS[name]
                    readings[name].append(measure(lambda: fn(module, left, right), args.iterations))
            for name, readings_for_method in readings.items():
                emit(event="operator", method=name, batch=batch, length=length, flow=flow,
                     median_ms=1000 * statistics.median(row[0] for row in readings_for_method),
                     rounds_ms=[1000 * row[0] for row in readings_for_method],
                     peak_extra_mib=max(row[1] for row in readings_for_method))
        del routed, left, right


def layer_norm_fp32(self, values):
    # Match the existing C550 baseline's workaround for BF16 layer norm.
    weight = self.weight.float() if self.weight is not None else None
    bias = self.bias.float() if self.bias is not None else None
    return F.layer_norm(values.float(), self.normalized_shape, weight, bias, self.eps).to(values.dtype)


@contextmanager
def replace_method(cls, name, implementation):
    original = getattr(cls, name)
    setattr(cls, name, implementation)
    try:
        yield
    finally:
        setattr(cls, name, original)


ATOM_FIELDS = {
    "ref_pos", "ref_charge", "ref_element", "ref_atom_name_chars",
    "ref_space_uid", "atom_attention_mask", "atom_to_token",
}
MSA_FIELDS = {"msa", "msa_attention_mask", "has_deletion", "deletion_value"}


def collate(examples, device):
    tokens = max(x["attention_mask"].shape[1] for x in examples)
    atoms = max(x["atom_attention_mask"].shape[1] for x in examples)
    out = {}
    for key in examples[0]:
        if key == "token_bonds":
            pads = [(0, 0, 0, tokens - x[key].shape[2], 0, tokens - x[key].shape[1]) for x in examples]
        elif key in MSA_FIELDS:
            pads = [(0, tokens - x[key].shape[2]) for x in examples]
        else:
            target = atoms if key in ATOM_FIELDS else tokens
            pads = [(0, 0) * (x[key].ndim - 2) + (0, target - x[key].shape[1]) for x in examples]
        out[key] = torch.cat([F.pad(x[key], pad) for x, pad in zip(examples, pads)]).to(device)
    return out


def full_model(args, device):
    model = EsmFold2Model.from_pretrained(
        args.model, dtype=torch.bfloat16, device_map={"": str(device)},
        low_cpu_mem_usage=True, local_files_only=True,
    ).eval()
    for batch, length in args.shapes:
        rng = random.Random(1124)
        samples = [
            prepare_protein_features("".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=length)))
            for _ in range(batch)
        ]
        features = collate(samples, device)

        def run():
            torch.manual_seed(7)
            return model.fold(**features, num_loops=4, num_sampling_steps=50, num_diffusion_samples=1)

        emit(event="fold_start", batch=batch, length=length)
        def snapshot(result):
            return (
                result.plddt.reshape(features["attention_mask"].shape)[features["attention_mask"]],
                result.sample_atom_coords.reshape(*features["atom_attention_mask"].shape, 3)
                [features["atom_attention_mask"]],
            )

        readings = {"einsum": [], args.candidate: []}
        implementations = {**METHODS, "c550": contract_c550}
        outputs = {}
        for label, method in (("einsum", "einsum"), (args.candidate, args.candidate), ("repeat", "einsum")):
            with replace_method(EsmFold2TriangleMultiplicativeUpdate, "_triangular_contract", implementations[method]):
                outputs[label] = snapshot(run())
        for repeat in range(args.repeats):
            order = list(readings)
            if repeat % 2:
                order.reverse()
            for name in order:
                with replace_method(EsmFold2TriangleMultiplicativeUpdate, "_triangular_contract", implementations[name]):
                    seconds, peak = measure(run, 1)
                readings[name].append((seconds, peak))
                emit(event="fold_round", method=name, batch=batch, length=length, round=repeat+1,
                     seconds=seconds, peak_extra_mib=peak)
        for name, rows in readings.items():
            emit(event="fold", method=name, batch=batch, length=length,
                 median_s=statistics.median(row[0] for row in rows), rounds_s=[row[0] for row in rows],
                 peak_extra_mib=max(row[1] for row in rows))
        for label in (args.candidate, "repeat"):
            for field, reference, actual in zip(("plddt", "coords"), outputs["einsum"], outputs[label]):
                emit(event="fold_accuracy", method=label, batch=batch, length=length,
                     field=field, **compare(reference, actual))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gpu", type=int, default=0)
    parser.add_argument("--mode", choices=("operator", "fold"), default="operator")
    parser.add_argument("--shapes", default="4x100,16x100,8x224,2x350,1x500,2x500")
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--iterations", type=int, default=4)
    parser.add_argument("--model", default="model")
    parser.add_argument("--candidate", choices=("bmm", "bmm_chunked", "c550"), default="c550")
    args = parser.parse_args()
    args.shapes = [tuple(map(int, shape.split("x"))) for shape in args.shapes.split(",")]

    torch.set_num_threads(2)
    device = torch.device(f"cuda:{args.gpu}")
    torch.cuda.set_device(device)
    torch.manual_seed(1124)
    emit(event="start", mode=args.mode, gpu=args.gpu, torch=torch.__version__,
         device=torch.cuda.get_device_name(device), shapes=args.shapes)
    with torch.inference_mode():
        if args.mode == "operator":
            operators(args, device)
        else:
            with replace_method(EsmFold2LayerNorm, "forward", layer_norm_fp32):
                full_model(args, device)


if __name__ == "__main__":
    main()
