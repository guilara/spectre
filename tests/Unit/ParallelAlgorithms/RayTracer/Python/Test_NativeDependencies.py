# Distributed under the MIT License.
# See LICENSE.txt for details.

import os
import re
import tempfile
import unittest
from pathlib import Path

INCLUDE = re.compile(r'^\s*#\s*include\s*[<"]([^">]+)[">]', re.MULTILINE)
TRACER = Path("ParallelAlgorithms/RayTracer")


def check_dependencies(root, target, sources, dependencies):
    """Check direct build edges and follow literal project includes."""
    production = target in {
        "RayTracer",
        "PyRayTracer",
        "RayTracerCore",
    }
    for dependency in dependencies:
        if dependency == "Test_RayTracerResearch" or (
            production and dependency.startswith("Test_")
        ):
            raise ValueError(f"{target} depends on {dependency}")

    seen = set()
    pending = [(source, target) for source in sources]
    while pending:
        path, parent = pending.pop()
        path = path.resolve()
        if path in seen or not path.is_relative_to(root):
            continue
        seen.add(path)
        relative = path.relative_to(root)
        if (
            relative.is_relative_to("support/BeamVariation")
            or relative.is_relative_to(Path("tests/Unit") / TRACER / "Research")
            or relative.is_relative_to("out")
            or (production and relative.is_relative_to("tests"))
        ):
            raise ValueError(f"{parent} uses {relative.as_posix()}")
        if path.suffix not in {".cpp", ".hpp", ".h", ".inc", ".tpp"}:
            continue
        for name in INCLUDE.findall(path.read_text()):
            for base in (path.parent, root / "src", root / "tests/Unit", root):
                candidate = base / name
                if candidate.is_file():
                    pending.append((candidate, relative.as_posix()))
                    break


class TestNativeDependencies(unittest.TestCase):
    def test_targets(self):
        root = Path(__file__).resolve().parents[5]
        manifest = Path(os.environ["RAY_TRACER_DEPENDENCIES"])
        # CMake lists the shared generated PCH as a source for each target.
        pch = manifest.parents[4] / "CMakeFiles/SpectrePch.dir/cmake_pch.hxx"
        checked = set()
        for row in manifest.read_text().splitlines():
            target, directory, files, links, manual = row.split("|")
            sources = [Path(directory) / f for f in files.split(";") if f]
            sources = [source for source in sources if source != pch]
            if target == "RayTracer":
                sources.extend((root / "src" / TRACER).rglob("*.hpp"))
            with self.subTest(target=target):
                self.assertTrue(sources)
                check_dependencies(
                    root, target, sources, links.split(";") + manual.split(";")
                )
            checked.add(target)
        self.assertTrue(
            {"RayTracer", "RayTracerCore", "Test_RayTracer"} <= checked
        )

    def test_controls(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory).resolve()
            study = root / "support/BeamVariation/Probe.inc"
            study.parent.mkdir(parents=True)
            study.touch()
            header = root / "src/Helper.hpp"
            header.parent.mkdir()
            source = root / "src/Consumer.cpp"
            source.write_text('#include "Helper.hpp"\n')
            header.write_text('#include "../support/BeamVariation/Probe.inc"\n')
            for target, entry in [
                ("RayTracer", header),
                ("PyRayTracer", source),
                ("Test_RayTracer", source),
            ]:
                with (
                    self.subTest(target=target),
                    self.assertRaisesRegex(
                        ValueError,
                        "src/Helper.hpp uses support/BeamVariation/Probe",
                    ),
                ):
                    check_dependencies(root, target, [entry], [])
            with self.assertRaisesRegex(
                ValueError, "Test_RayTracer depends on Test_RayTracerResearch"
            ):
                check_dependencies(
                    root, "Test_RayTracer", [], ["Test_RayTracerResearch"]
                )
            fixture = root / "tests/Unit/Fixture.hpp"
            with self.assertRaisesRegex(
                ValueError, "RayTracer uses tests/Unit"
            ):
                check_dependencies(root, "RayTracer", [fixture], [])
            header.write_text("// Ordinary header\n")
            check_dependencies(root, "Test_RayTracer", [source], ["RayTracer"])
            check_dependencies(
                root, "Test_RayTracerResearch", [source], ["RayTracer"]
            )


if __name__ == "__main__":
    unittest.main()
