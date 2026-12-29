# Distributed under the MIT License.
# See LICENSE.txt for details.

import json
import unittest
from unittest.mock import patch

from click.testing import CliRunner
from Fixture import DOCUMENT, Case

from spectre.__main__ import cli
from spectre.IO.StarCatalog import Prepare as p


class TestPrepare(Case):
    def invoke(self, *flags, code=0, **kwargs):
        result = CliRunner().invoke(
            cli, ["prepare-star-catalog", str(self.file), *flags], **kwargs
        )
        self.assertEqual(
            result.exit_code, code, (result.output, result.exception)
        )
        return result.output

    def test_dispatch(self):
        self.assertIn("prepare-star-catalog", cli.list_commands(None))
        self.assertIs(
            cli.get_command(None, "prepare-star-catalog"),
            p.prepare_star_catalog_command,
        )
        self.assertIn("No deployable", self.invoke("--help"))
        before = self.snapshot()
        info = json.loads(self.invoke("--dry-run"))
        self.assertEqual(info["rows"], "unknown")
        self.assertEqual(info["output"], str(self.root / "output"))
        self.assertIn("Deployment unavailable", self.invoke(code=3))
        self.assertIn("disabled", self.invoke("--acquire-only", code=3))
        self.invoke("--verify-only", code=5)
        self.invoke("--acquire-only", "--offline", code=5)
        self.invoke("--verify-only", "--dry-run", code=2)
        self.invoke(
            code=2, default_map={"prepare-star-catalog": {"dry_run": True}}
        )
        self.assertEqual(self.snapshot(), before)

    def test_explicit_esa(self):
        self.invoke("--live", "--acquire-only", code=2)
        self.file.write_text(DOCUMENT + "Provider: ESA\n")
        before = self.snapshot()
        with patch("spectre.IO.StarCatalog.Esa.Transport.request") as send:
            self.invoke("--live", code=2)
            self.invoke("--live", "--offline", "--acquire-only", code=2)
            self.invoke("--live", "--dry-run", code=2)
            self.invoke("--acquire-only", code=5)
            self.invoke("--verify-only", code=5)
            self.invoke(code=3)
            self.assertEqual(
                json.loads(self.invoke("--dry-run"))["provider"]["stripes"],
                [[0.0, 360.0]],
            )
            send.assert_not_called()
        self.assertEqual(before, self.snapshot())

    def test_pipeline(self):
        self.archive.events["poll"] = [b"QUEUED"]
        run = p.execute
        with patch.object(
            p,
            "execute",
            side_effect=lambda *args, **kwargs: run(
                *args, transport=self.archive, clock=lambda: self.now, **kwargs
            ),
        ):
            self.invoke("--acquire-only", code=4)
            self.now += 5
            result = json.loads(self.invoke("--acquire-only"))
            self.assertFalse(result["deployable"])
            self.assertEqual(result["rows"], 3)
            self.archive.calls.clear()
            snapshot = self.snapshot()
            self.assertTrue(json.loads(self.invoke("--dry-run"))["verified"])
            for args in (
                ["--verify-only"],
                ["--acquire-only", "--offline"],
                ["--acquire-only"],
            ):
                self.assertEqual(json.loads(self.invoke(*args)), result)
            self.assertEqual(self.snapshot(), snapshot)
            self.assertFalse(self.archive.calls)
            self.file.write_text(
                DOCUMENT.replace("Output: output", "Output: other")
                + "Limits: {DiskGiB: 0.001}\n"
            )
            self.invoke("--acquire-only", code=6)

    def test_other_fields(self):
        for center in ("[81.28,-69.78]", "[10.6847,41.2688]", "[359.9,90]"):
            self.file.write_text(
                DOCUMENT.replace("[0, 0]", center)
                + "Products: {Color: D1Preview, ShiftRange: [1.0,1.0], Preview:"
                " Density}\n"
            )
            self.assertEqual(
                json.loads(self.invoke("--dry-run"))["shells"][0]["cone"][:2],
                json.loads(center),
            )
            self.invoke("--acquire-only", code=3)

    def test_invalid(self):
        for old, new in [
            ("Version: 1", "Version: true"),
            ("GaiaDR4", "DR3"),
            ("ICRS", "Galactic"),
            ("[0, 0]", "[360,0]"),
            ("[0, 0]", "[1,-91]"),
            ("[0, 0]", "[1]"),
            ("[0, 0]", "[false,0]"),
            ("[0, 0]", "[.nan,0]"),
            ("RadiusDeg: 2", "RadiusDeg: .inf"),
            ("RadiusDeg: 2", "RadiusDeg: 0"),
            ("[18]", "[18,17]"),
            ("[18]", "[19]"),
            ("[18]", "[18,18]"),
            ("[18]", "x"),
            ("Output: output", "Output: cache/sub"),
            ("Output: output", "Output: ."),
            ("Cache: cache", "Cache: ../" + self.root.name + "/output"),
        ]:
            with self.subTest(new=new):
                self.file.write_text(DOCUMENT.replace(old, new))
                self.invoke("--dry-run", code=2)
        for suffix in [
            "Version: 1",
            "Foo: 1",
            "---\n{}",
            "Limits: {Workers: true}",
            "Limits: {OutstandingJobs: 2}",
            "Limits: {MemoryGiB: 0}",
            "Products: {ShiftRange: [1,2]}",
            "Products: {Color: wrong}",
            "Products: &p {Color: *p}",
            "Products: !!python/object:os.system {}",
            "Products: " + "[" * 20 + "]" * 20,
            "#" * 65537,
        ]:
            self.file.write_text(DOCUMENT + suffix)
            self.invoke("--dry-run", code=2)
        (self.root / "cache").symlink_to(self.root)
        self.file.write_text(DOCUMENT)
        self.invoke("--dry-run", code=2)


if __name__ == "__main__":
    unittest.main()
