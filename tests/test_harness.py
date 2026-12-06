import json, os, pathlib, subprocess, sys, tempfile, unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "harness"))
import cite


class Flow(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.env = dict(os.environ, HARNESS_LEDGER=self.tmp.name)

    def run_cli(self, *a, ok=True):
        r = subprocess.run([sys.executable, str(ROOT / "harness" / "ledger.py"), *a], env=self.env, capture_output=True, text=True)
        if ok:
            self.assertEqual(r.returncode, 0, r.stderr)
        return r

    def test_order_and_gate(self):
        hid = self.run_cli("add", "--title", "t", "--claim", "c", "--track", "public").stdout.strip()
        self.assertEqual(hid, "H001")
        r = self.run_cli("result", hid, "--status", "supported", "--summary", "s", ok=False)
        self.assertNotEqual(r.returncode, 0)
        self.run_cli("prereg", hid, "--prediction", "p", "--kill", "k", "--plan", "pl")
        r = self.run_cli("result", hid, "--status", "supported", "--summary", "s", "--artifact", "nope.png", ok=False)
        self.assertNotEqual(r.returncode, 0)
        self.run_cli("result", hid, "--status", "supported", "--summary", "s", "--effect", "d=1", "--uncertainty", "CI",
                     "--artifact", "README.md", "--control", "neg", "--replication", "second method")
        g = json.loads(self.run_cli("gate", "--json").stdout)[0]
        self.assertEqual(g["tier"], "candidate")
        self.run_cli("review", hid, "--lens", "stats", "--refuted", "no", "--reason", "r")
        self.run_cli("review", hid, "--lens", "biology", "--refuted", "no", "--reason", "r")
        self.run_cli("novelty", hid, "--known", "no", "--notes", "n")
        h = json.loads((pathlib.Path(self.tmp.name) / "H001.json").read_text())
        h["citations"] = [{"pmid": "1", "quote": "q", "verified": True}]
        (pathlib.Path(self.tmp.name) / "H001.json").write_text(json.dumps(h))
        g = json.loads(self.run_cli("gate", "--json").stdout)[0]
        self.assertEqual(g["tier"], "finding", g["unmet"])
        self.run_cli("review", hid, "--lens", "x", "--refuted", "yes", "--reason", "r")
        self.assertEqual(json.loads(self.run_cli("gate", "--json").stdout)[0]["tier"], "candidate")

    def test_prereg_closed_after_result(self):
        hid = self.run_cli("add", "--title", "t", "--claim", "c", "--track", "dan").stdout.strip()
        self.run_cli("prereg", hid, "--prediction", "p", "--kill", "k", "--plan", "pl")
        self.run_cli("result", hid, "--status", "refuted", "--summary", "s")
        self.assertNotEqual(self.run_cli("prereg", hid, "--prediction", "p2", "--kill", "k", "--plan", "pl", ok=False).returncode, 0)

    def test_cite(self):
        text = "Here we show that IDH1(R132H) contains an immunogenic epitope."
        self.assertTrue(cite.verify("1", "contains an immunogenic epitope", text)[0])
        self.assertFalse(cite.verify("1", "contains a tolerogenic epitope here", text)[0])
        self.assertFalse(cite.verify("1", "epitope", text)[0])


if __name__ == "__main__":
    unittest.main()
