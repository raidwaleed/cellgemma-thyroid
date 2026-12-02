"""Functional test of the fp16 fixes on a TINY random Gemma4 text model on CPU (real transformers 5.25.0 classes).
Weights are scaled so the naive fp16 forward overflows exactly like the real model (MLP act*up/down_proj and PLE branch); the fixed fp16 forward must be finite
and close to the fp32 forward."""
import sys, json, copy, types, torch
sys.path.insert(0, "/workspace/cellgemma-thyroid/scripts")
from transformers.models.gemma4.configuration_gemma4 import Gemma4TextConfig
from transformers.models.gemma4 import modeling_gemma4 as mg
torch.manual_seed(0)
base = json.load(open("/workspace/cellgemma-thyroid/diag/cfg/config.json"))
base.update(hidden_size=64, intermediate_size=128, num_hidden_layers=4, hidden_size_per_layer_input=16, num_attention_heads=2, num_key_value_heads=1, head_dim=16,
            vocab_size=300, vocab_size_per_layer_input=300, num_kv_shared_layers=1, layer_types=["sliding_attention", "sliding_attention", "full_attention", "full_attention"],
            sliding_window=8, per_layer_config={"2": {"head_dim": 32}, "3": {"head_dim": 32}}, max_position_embeddings=256)
for k in ("transformers_version",): base.pop(k, None)
cfg = Gemma4TextConfig(**base)
model = mg.Gemma4ForCausalLM(cfg).eval()
# engineer overflow: big gate/up weights in the MLPs, big PLE projection
with torch.no_grad():
    for l in model.model.layers:
        l.mlp.gate_proj.weight.mul_(500); l.mlp.up_proj.weight.mul_(500); l.mlp.down_proj.weight.mul_(100)
        l.per_layer_projection.weight.mul_(20000); l.per_layer_input_gate.weight.mul_(200)
ids = torch.randint(5, 300, (1, 24))
ref = model(ids, output_hidden_states=True).logits[0, -1].float()     # fp32 reference
print("fp32 logits finite:", bool(torch.isfinite(ref).all()))
m16 = copy.deepcopy(model).half()
# naive fp16
with torch.no_grad(): out_naive = m16(ids).logits[0, -1].float()
print("naive fp16 finite:", bool(torch.isfinite(out_naive).all()))
# fixed fp16 (exec the notebook definitions)
ns = {"rc": None, "np": __import__("numpy"), "math": __import__("math"), "re": __import__("re"), "gc": __import__("gc")}
src = open("/workspace/cellgemma-thyroid/scripts/nb_cells_t4.py").read()
exec(src.split("FIXES = r'''")[1].split("'''")[0].replace("#@title", "#"), ns)
ns["install_mlp_patch"](); ns["install_ple_patch"](m16)
with torch.no_grad(): out_fix = m16(ids).logits[0, -1].float()
fin = bool(torch.isfinite(out_fix).all()); print("fixed fp16 finite:", fin)
lr, lf = torch.log_softmax(ref, -1), torch.log_softmax(out_fix, -1)
kl = float((lr.exp() * (lr - lf)).sum()); cos = float(torch.nn.functional.cosine_similarity(ref, out_fix, dim=0))
print(f"KL(ref||fixed16) = {kl:.2e}; logit cosine {cos:.6f}; top1 agree {int(ref.argmax() == out_fix.argmax())}")
assert not torch.isfinite(out_naive).all(), "test is not exercising the overflow (naive fp16 should fail)"
assert fin and kl < 5e-3 and cos > 0.999, "fixed fp16 is not close to fp32"
ns["uninstall_mlp_patch"]()
print("PATCH TEST PASSED")
