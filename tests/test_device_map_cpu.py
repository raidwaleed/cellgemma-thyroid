"""CPU test: the T4 device_map covers every parameter of the real CellGemma config (meta init, no weights)."""
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path("/workspace/cellgemma-thyroid")
sys.path.insert(0, str(ROOT / "scripts"))
import t4_load as T  # noqa: E402

CFG = ROOT / "tests/fixtures/cellgemma_e4b_cfg"


class DeviceMapCPU(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from accelerate import init_empty_weights
        from accelerate.utils.modeling import check_device_map
        from transformers import AutoConfig, AutoModelForCausalLM
        assert (CFG / "config.json").is_file(), CFG
        cls._check = staticmethod(check_device_map)
        cfg = AutoConfig.from_pretrained(str(CFG))
        with init_empty_weights():
            cls.model = AutoModelForCausalLM.from_config(cfg)
        cls.cfg = cfg

    def test_config_is_cellgemma_e4b(self):
        self.assertEqual(self.cfg.model_type, "gemma4_text")
        self.assertEqual(self.cfg.num_hidden_layers, 42)
        self.assertTrue(self.cfg.tie_word_embeddings)

    def test_incomplete_map_reproduces_kaggle_run3_error(self):
        old = {f"model.layers.{i}": (0 if i < 32 else 1) for i in range(42)}
        old.update({"model.embed_tokens": 0, "lm_head": 0, "model.embed_tokens_per_layer": 1, "model.norm": 1})
        with self.assertRaises(ValueError) as cm:
            self._check(self.model, old)
        msg = str(cm.exception)
        self.assertIn("model.per_layer_model_projection.weight", msg)
        self.assertIn("model.per_layer_projection_norm.weight", msg)

    def test_complete_map_covers_every_state_dict_tensor(self):
        dm = T.t4x2_device_map(self.model, n_gpu=2)
        for key in ("model.per_layer_model_projection", "model.per_layer_projection_norm",
                    "model.embed_tokens_per_layer", "model.embed_tokens", "model.norm", "lm_head",
                    "model.layers.0", "model.layers.41"):
            self.assertIn(key, dm, key)
        self.assertEqual(dm["model.embed_tokens"], dm["lm_head"], "tied weights must share a device")
        self.assertEqual(dm["model.embed_tokens_per_layer"], 1)
        self.assertEqual(dm["model.per_layer_model_projection"], 1)
        self.assertEqual(dm["model.per_layer_projection_norm"], 1)
        self._check(self.model, dm)  # raises ValueError if any tensor is uncovered

    def test_map_from_config_path_alone_no_weights(self):
        # building the map should not need a pre-built model
        dm = T.t4x2_device_map(config_path=str(CFG))
        self._check(self.model, dm)

    def test_short_memory_asks_for_restart_and_does_not_retry(self):
        rows = [dict(i=0, free=int(7.06 * 2**30), total=int(14.56 * 2**30), allocated=0, reserved=0),
                dict(i=1, free=int(7.06 * 2**30), total=int(14.56 * 2**30), allocated=int(7.38 * 2**30), reserved=int(7.38 * 2**30))]
        self.assertFalse(T.cuda_enough_free(rows, min_free_gib=11.0))
        self.assertTrue(T.cuda_enough_free(
            [dict(i=0, free=int(13 * 2**30), total=int(14.56 * 2**30)),
             dict(i=1, free=int(13 * 2**30), total=int(14.56 * 2**30))],
            min_free_gib=11.0,
        ))
        with patch.object(T, "cuda_mem_report", return_value=rows):
            with self.assertRaises(SystemExit) as cm:
                T.require_free_memory("after failed load + cleanup")
        self.assertIn("Restart session", str(cm.exception))
        self.assertIn("Do not rerun the load cell", str(cm.exception))


if __name__ == "__main__":
    unittest.main()
