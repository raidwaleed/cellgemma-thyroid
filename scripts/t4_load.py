"""T4 x2 load helpers for CellGemma: complete device_map, CUDA cleanup, memory guard.
No weight download. Used by the Kaggle notebook (source is embedded) and by tests/test_device_map_cpu.py."""
import gc
import os

RESTART_MSG = (
    "GPU memory is not free enough for a safe retry. Kaggle run 3 (2 Dec 2026) leaked ~7.4 GiB on GPU 1 "
    "after a failed explicit device_map, and the device_map='auto' fallback then OOM'd "
    "(tried to allocate 7.08 GiB with only 7.06 GiB free). "
    "Do not rerun the load cell in this session. Use Run > Restart session "
    "(or Restart & clear all outputs), then Run All."
)
MIN_FREE_GIB_2GPU = 11.0  # each 14.6 GiB T4 should be nearly empty before a 16-bit load (~7-8 GiB of weights per card)


def t4x2_max_memory(cap="13GiB"):
    """13 GiB cap on each 14.6 GiB T4, leaving room for the CUDA context and the ~4.2k-token KV cache."""
    import torch
    n = torch.cuda.device_count() if getattr(torch, "cuda", None) and torch.cuda.is_available() else 0
    return {i: cap for i in range(n)}


def cuda_mem_report(label):
    import torch
    rows = []
    if not (getattr(torch, "cuda", None) and torch.cuda.is_available()):
        print(f"[{label}] CUDA not available")
        return rows
    for i in range(torch.cuda.device_count()):
        alloc = torch.cuda.memory_allocated(i)
        reserved = torch.cuda.memory_reserved(i)
        try:
            free, tot = torch.cuda.mem_get_info(i)
        except Exception:
            tot = torch.cuda.get_device_properties(i).total_memory
            free = max(0, tot - reserved)
        rows.append(dict(i=i, free=free, total=tot, allocated=alloc, reserved=reserved))
        print(f"[{label}] cuda:{i} allocated {alloc / 2**30:.2f} GiB reserved {reserved / 2**30:.2f} GiB "
              f"free {free / 2**30:.2f}/{tot / 2**30:.2f} GiB")
    return rows


def cuda_enough_free(rows, min_free_gib=MIN_FREE_GIB_2GPU):
    if not rows:
        return True
    return all(r["free"] / 2**30 >= min_free_gib for r in rows)


def release_cuda(*objs):
    """Drop leftover module references, collect, and empty the CUDA cache. Call this before any retry."""
    import torch
    for o in objs:
        try:
            del o
        except Exception:
            pass
    gc.collect()
    if getattr(torch, "cuda", None) and torch.cuda.is_available():
        try:
            torch.cuda.empty_cache()
        except Exception:
            pass


def require_free_memory(label, min_free_gib=MIN_FREE_GIB_2GPU):
    rows = cuda_mem_report(label)
    if not cuda_enough_free(rows, min_free_gib):
        detail = "; ".join(f"cuda:{r['i']} free {r['free'] / 2**30:.2f} GiB" for r in rows)
        raise SystemExit(f"{RESTART_MSG}  Current: {detail}")
    return rows


def empty_cellgemma(config_path=None, model_id=None):
    """Gemma4ForCausalLM on the meta device from config only — no weight download."""
    from accelerate import init_empty_weights
    from transformers import AutoConfig, AutoModelForCausalLM
    src = config_path or model_id
    if src is None:
        src = globals().get("rc").MODEL_ID if "rc" in globals() else "google/cellgemma-e4b"
    cfg = AutoConfig.from_pretrained(src)
    with init_empty_weights():
        return AutoModelForCausalLM.from_config(cfg)


def t4x2_device_map(model=None, n_gpu=2, config_path=None, model_id=None):
    """Complete device_map built from the model's actual children, so every state_dict tensor is assigned.

    cuda:0: token embeddings, tied lm_head, decoder layers 0-31.
    cuda:1: embed_tokens_per_layer (~6 GiB), per_layer_model_projection, per_layer_projection_norm,
            final norm, rotary_emb, and decoder layers 32-41.
    """
    own = model is None
    if model is None:
        model = empty_cellgemma(config_path=config_path, model_id=model_id)
    inner = model.model if hasattr(model, "model") else model
    n_layers = len(inner.layers)
    split = 32 if n_layers >= 42 else max(1, (n_layers * 3) // 4)
    dm = {f"model.layers.{i}": (0 if i < split else 1) for i in range(n_layers)}
    for name, _ in inner.named_children():
        if name == "layers":
            continue
        dm[f"model.{name}"] = 0 if name == "embed_tokens" else (1 if n_gpu > 1 else 0)
    for name, _ in model.named_children():
        if name == "model":
            continue
        dm[name] = 0 if name == "lm_head" else (1 if n_gpu > 1 else 0)
    if own:
        del model
        gc.collect()
    return dm
