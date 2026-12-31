# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Exercise release transactions without building spatial products."""

import json
import shutil
import struct
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from click.testing import CliRunner

from spectre.IO.StarCatalog import Package as pkg
from spectre.IO.StarCatalog.SurveyCli import survey


class TestPackage(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.home = Path(temp.name)
        self.root = self.home / "package"
        self.runner = CliRunner()
        self.sources = {}
        for k, name in enumerate(pkg.SOURCES):
            d = self.home / name
            d.mkdir()
            for item in pkg.BASE + (
                "plan.json",
                "manifest.json",
                "0.fit",
                "tree",
            ):
                (d / item).write_bytes((name + item).encode())
            (d / "rows").write_bytes(struct.pack("<q48x", k + 1))
            (d / "locations").write_bytes(bytes(9))
            (d / "import.json").write_bytes(
                pkg.encode(
                    dict(schema=pkg.SCHEMA, population=name, scope="complete")
                )
            )
            (d / "plan.json").write_text('{"count":1,"block":1024}')
            self.sources[name] = (
                1,
                pkg.digest(d / "manifest"),
                pkg.digest(d / "manifest.json"),
                name,
            )
        self.xyz = self.home / "xyz"
        self.xyz.write_bytes(b"fixture")
        self.notices = self.home / "notices"
        self.notices.mkdir()
        (self.notices / "terms").write_bytes(b"terms")
        # Only the native process is doubled. Its full release inputs
        # are tested separately with the real StarCheckD1 target.
        for target, value in [
            ("SOURCES", self.sources),
            ("XYZ", pkg.digest(self.xyz)),
            ("NOTICES", {"terms": pkg.digest(b"terms")}),
        ]:
            mock = patch.object(pkg, target, value)
            mock.start()
            self.addCleanup(mock.stop)
        native = patch.object(pkg.subprocess, "run", side_effect=self.check)
        native.start()
        self.addCleanup(native.stop)

    def check(self, args, **kwargs):
        _, base, bpin, fit, fpin, xyz, xpin, *index = args
        name = base.parent.name
        valid = (
            pkg.digest(base / "manifest") == bpin
            and pkg.digest(fit / "manifest.json") == fpin
            and pkg.digest(xyz) == xpin
            and (fit / "0.fit").read_bytes() == (name + "0.fit").encode()
        )
        if index:
            valid = (
                valid
                and (index[0] / "tree").read_bytes() == (name + "tree").encode()
            )
        return pkg.subprocess.CompletedProcess(args, 0 if valid else 1)

    def call(self, *args, fail=False):
        result = self.runner.invoke(survey, ["package", *map(str, args)])
        if fail:
            self.assertNotEqual(result.exit_code, 0)
        elif result.exception:
            raise result.exception
        return result.output.strip()

    def stage(self, fail=False):
        d = self.home / "Original"
        self.call(
            "stage",
            self.root,
            "--base",
            d,
            "--fits",
            d,
            "--response",
            self.xyz,
            "--notices",
            self.notices,
            fail=fail,
        )

    def release(self, lmc=None, fail=False):
        d = self.home / ("Exterior" if lmc else "Original")
        extra = ["--base", d, "--fits", d, "--lmc-pin", lmc] if lmc else []
        return self.call(
            "extend" if lmc else "complete",
            self.root,
            "--index",
            d,
            "--index-pin",
            pkg.digest(d / "tree"),
            "--verified-lookup",
            *extra,
            fail=fail,
        )

    def test_transfer(self):
        self.stage()
        self.stage()
        self.assertFalse((self.root / "LMC.yaml").exists())
        self.call("complete", self.root, fail=True)
        lmc = self.release()
        self.assertEqual(self.release(), lmc)
        self.root = self.root.rename(self.home / "relocated")
        a = self.root / "LMC.yaml"
        files = self.call("list", a, "--pin", lmc)
        bad = self.home / "Exterior/tree"
        data = bad.read_bytes()
        bad.write_bytes((self.home / "Original/tree").read_bytes())
        self.release(lmc, fail=True)
        self.assertFalse((self.root / "AllSky.yaml").exists())
        self.call("verify", a, "--pin", lmc)
        # Discard the rejected fixture only.
        (self.root / "Exterior/Index/tree").unlink()
        bad.write_bytes(data)
        both = self.release(lmc)
        self.assertEqual(self.release(lmc), both)
        self.assertEqual(files, self.call("list", a, "--pin", lmc))
        self.assertNotIn("Exterior", files)
        dest = self.home / "transfer"
        full = self.call("list", self.root / "AllSky.yaml", "--pin", both)
        self.assertTrue(set(files.splitlines()) < set(full.splitlines()))
        for names, view, seal in [(files, "LMC", lmc), (full, "AllSky", both)]:
            for rel in names.splitlines():
                if not (dest / rel).exists():
                    (dest / rel).parent.mkdir(parents=True, exist_ok=True)
                    shutil.copyfile(self.root / rel, dest / rel)
            self.call("verify", dest / (view + ".yaml"), "--pin", seal)
        self.call("verify", dest / "LMC.yaml", "--pin", lmc)

    def test_failed_copy(self):
        with patch.object(shutil, "copyfileobj", side_effect=OSError):
            self.stage(fail=True)
        self.stage()
        path = self.root / "Original/Fits/0.fit"
        path.write_bytes(b"x")
        self.stage(fail=True)
        self.assertEqual(path.read_bytes(), b"x")
        self.release(fail=True)
        self.assertFalse((self.root / "LMC.yaml").exists())

    def test_resealed_corruption(self):
        self.stage()
        self.release()
        view = self.root / "LMC.yaml"
        sums = self.root / "Checksums/LMC.sha256"
        for path, wrong in [
            (view, view.read_bytes().replace(b"ICRS", b"fk5")),
            (self.root / "Response/local.bin", b"bad response"),
            (
                self.root / "Original/Fits/manifest.json",
                (self.home / "Exterior/manifest.json").read_bytes(),
            ),
        ]:
            before = path.read_bytes()
            inventory = sums.read_bytes()
            path.write_bytes(wrong)
            sums.write_bytes(
                inventory.replace(
                    pkg.digest(before).encode(), pkg.digest(wrong).encode()
                )
            )
            self.call("verify", view, "--pin", pkg.digest(sums), fail=True)
            path.write_bytes(before)
            sums.write_bytes(inventory)

    def test_duplicate_id(self):
        self.stage()
        seal = self.release()
        shutil.copyfile(
            self.home / "Original/rows", self.home / "Exterior/rows"
        )
        self.release(seal, fail=True)
        self.assertFalse((self.root / "AllSky.yaml").exists())
        self.call("verify", self.root / "LMC.yaml", "--pin", seal)

    def test_integrity(self):
        self.stage()
        seal = self.release()
        view = self.root / "LMC.yaml"
        self.call("verify", view, "--pin", "0" * 64, fail=True)
        original = view.read_bytes()
        for old, new in [
            (b"StarCatalog-1", b"StarCatalog-9"),
            (b"ICRS", b"fk5"),
            (b"Original/Base", b"../Base"),
            (b"Original/Base", b"/Base"),
            (b'"kind":', b'"kind":"duplicate","kind":'),
        ]:
            view.write_bytes(original.replace(old, new))
            self.call("verify", view, "--pin", seal, fail=True)
        obj = json.loads(original)
        obj["populations"] *= 2
        view.write_bytes(pkg.encode(obj))
        self.call("verify", view, "--pin", seal, fail=True)
        view.write_bytes(original)
        for rel in [
            "Response/local.bin",
            "Original/Fits/manifest.json",
            "Original/Fits/0.fit",
            "Original/Index/tree",
        ]:
            path = self.root / rel
            saved = path.read_bytes()
            path.unlink()
            self.call("verify", view, "--pin", seal, fail=True)
            path.symlink_to(self.xyz)
            self.call("verify", view, "--pin", seal, fail=True)
            path.unlink()
            path.write_bytes(b"bad")
            self.call("verify", view, "--pin", seal, fail=True)
            path.write_bytes(saved)
        self.call("verify", view, "--pin", seal)


if __name__ == "__main__":
    unittest.main()
