"""Negative controls for the evidence gates. No files are changed."""
import unittest
import json
from replay import validate, here

class GateTests(unittest.TestCase):
    def test_refusal(self):
        reason = "Outside wet cylinder range"
        log = ("LOG_SUCCESS | info | The initialization finished successfully.\n"
               "LOG_ASSERT | error | " + reason)
        validate("Bench", "dry", log, "Bench", reason)
        for model, altered, error in [
            ("FixedStart", log, AssertionError),
            ("Bench", log + "\nThe simulation finished successfully.", AssertionError),
            ("Bench", log.splitlines()[1], AssertionError),
            ("Bench", log + "\nCannot override parameter x0", RuntimeError),
            ("Bench", log.replace("error","warning"), AssertionError),
        ]:
            with self.subTest(model=model, log=altered), self.assertRaises(error):
                validate("Bench", "dry", altered, model, reason)

    def test_reference(self):
        import reference
        baseline = json.loads((here/"reference.json").read_text())
        reference.check_baseline(baseline)
        next(iter(baseline["cases"].values()))["error"][0] += 1e-14
        with self.assertRaisesRegex(AssertionError,"Reference baseline mismatch"):
            reference.check_baseline(baseline)

if __name__ == "__main__":
    unittest.main()
