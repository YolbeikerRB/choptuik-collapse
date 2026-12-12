import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


BIN_DIR = Path(sys.argv.pop(1)).resolve()


def command(solver, save="T", family="A"):
    return [str(BIN_DIR / f"mkge-{solver}"), "1e-8", "200", "1", "2", family, save, "1000"]


class OutputFilesTest(unittest.TestCase):
    def run_solver(self, root, solver, save="T", family="A"):
        result = subprocess.run(command(solver, save, family), cwd=root,
                                capture_output=True, timeout=120)
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_original_names_overwrite_and_append(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            runs = root / "Data" / "runs" / "run-existing"
            runs.mkdir(parents=True)
            sentinel = runs / "result.hdf5"
            sentinel.write_bytes(b"existing run")

            polar_file = root / "Data" / "hdf5" / "CCA_2.0d_1.000e-08_200.hdf5"
            polar_file.parent.mkdir()
            polar_file.write_bytes(b"old output")
            polar_log = root / "Data" / "logs" / "fA-ac_2.000.dat"
            self.run_solver(root, "1-grid")
            self.assertEqual(polar_file.read_bytes()[:8], b"\x89HDF\r\n\x1a\n")
            self.assertEqual(len(polar_log.read_text().splitlines()), 1)

            with polar_file.open("ab") as output:
                output.write(b"trailing marker")
            self.run_solver(root, "1-grid")
            self.assertFalse(polar_file.read_bytes().endswith(b"trailing marker"))
            self.run_solver(root, "fmr")
            self.assertEqual(polar_file.read_bytes()[:8], b"\x89HDF\r\n\x1a\n")
            self.assertEqual(len(polar_log.read_text().splitlines()), 3)

            self.run_solver(root, "pg", family="B")
            pg_file = root / "Data" / "hdf5" / "CCPGB_2.0d_1.000e-08_200.hdf5"
            pg_log = root / "Data" / "logs" / "fPGB-ac_2.000.dat"
            self.assertEqual(pg_file.read_bytes()[:8], b"\x89HDF\r\n\x1a\n")
            self.assertEqual(len(pg_log.read_text().splitlines()), 1)
            self.assertEqual(sentinel.read_bytes(), b"existing run")
            self.assertEqual(list(runs.parent.iterdir()), [runs])

    def test_no_save_preserves_hdf5_and_appends_logs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            hdf = root / "Data" / "hdf5"
            hdf.mkdir(parents=True)
            for name in ("CCA_2.0d_1.000e-08_200.hdf5",
                         "CCPGA_2.0d_1.000e-08_200.hdf5"):
                (hdf / name).write_bytes(b"preserve")
            for solver in ("1-grid", "fmr", "pg"):
                self.run_solver(root, solver, save="F")
            self.assertTrue(all(path.read_bytes() == b"preserve" for path in hdf.iterdir()))
            self.assertEqual(len((root / "Data/logs/fA-ac_2.000.dat").read_text().splitlines()), 2)
            self.assertEqual(len((root / "Data/logs/fPGA-ac_2.000.dat").read_text().splitlines()), 1)
            self.assertFalse((root / "Data/runs").exists())

    def test_output_errors_are_reported(self):
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / "Data").write_text("not a directory")
            for solver in ("1-grid", "fmr", "pg"):
                result = subprocess.run(command(solver, "F"), cwd=tmp, capture_output=True, timeout=120)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(b"Unable to create", result.stderr)
        with tempfile.TemporaryDirectory() as tmp:
            for solver in ("1-grid", "fmr", "pg"):
                args = command(solver, "F")
                args[4] = "1e300"
                result = subprocess.run(args, cwd=tmp, capture_output=True, timeout=120)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(b"Output path is too long", result.stderr)


if __name__ == "__main__":
    unittest.main()
