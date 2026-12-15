import time
import unittest
import io
from unittest.mock import patch

from src.utils.progress import SimpleProgress, progress, progress_context


class TestSimpleProgress(unittest.TestCase):
    """Test SimpleProgress class."""

    def test_iteration_yields_every_item(self):
        """Wrapping a sized iterable, a generator, or None-total progress is a no-op."""
        data = list(range(10))
        def generator():
            for i in range(5):
                yield i

        with patch('sys.stdout', new=io.StringIO()) as fake_out:
            self.assertEqual(list(progress(data, desc="Sized")), data)
            self.assertEqual(list(progress(generator(), desc="Generated")), list(range(5)))
            self.assertEqual(list(progress([], desc="Empty")), [])
            self.assertEqual(list(SimpleProgress(desc="Wrapped").wrap(data)), data)
            self.assertEqual(list(SimpleProgress().wrap(range(3))), [0, 1, 2])
        output = fake_out.getvalue()
        for label in ("Sized:", "Generated:", "Empty:", "Wrapped:"):
            self.assertIn(label, output)

    def test_manual_update_and_close(self):
        """update() advances known and unknown totals and close() ends the bar."""
        with patch('sys.stdout', new=io.StringIO()) as fake_out:
            with progress(total=10, desc="Manual") as p:
                p.update(4)
                p.update(6)
            with progress(total=None, desc="Unknown") as p:
                p.update(1)
            p = SimpleProgress(total=10, desc="Closed")
            p.update(5)
            p.close()
        output = fake_out.getvalue()
        self.assertIn("Manual:", output)
        self.assertIn("100%", output)
        self.assertIn("Closed:", output)

    def test_wrap_requires_iterable(self):
        """Test wrap method with no iterable provided."""
        with patch('sys.stdout', new=io.StringIO()):
            with self.assertRaises(ValueError) as cm:
                list(SimpleProgress(desc="NoIter").wrap(None))
            self.assertIn("No iterable provided", str(cm.exception))

    def test_options_reach_the_rendered_bar(self):
        """unit, ncols, dynamic_ncols, leave and unit_scale stay accepted."""
        with patch('sys.stdout', new=io.StringIO()) as fake_out:
            SimpleProgress(total=100, unit="bytes", ncols=80, desc="Unit").update(50)
            SimpleProgress(total=100, dynamic_ncols=True, desc="Dynamic").update(50)
            SimpleProgress(total=100, leave=False, desc="Leave").update(100)
            for _ in progress(range(100000), desc="Scale", unit_scale=True):
                pass
        output = fake_out.getvalue()
        self.assertIn("bytes", output)
        self.assertIn("Scale:", output)
        self.assertIn("Dynamic:", output)
        self.assertIn("Leave:", output)

    def test_context_manager_exception(self):
        """Test context manager with exception."""
        with patch('sys.stdout', new=io.StringIO()) as fake_out:
            with self.assertRaises(ValueError):
                with SimpleProgress(total=10, desc="Exception") as p:
                    p.update(5)
                    raise ValueError("Test exception")

        output = fake_out.getvalue()
        self.assertIn("Exception:", output)

    def test_progress_context_returns_updater(self):
        """progress_context is the public alias used by workflows."""
        with patch('sys.stdout', new=io.StringIO()):
            with progress_context(total=2, desc="Alias") as p:
                p.update(1)
                p.update(1)

    def test_tqdm_import_error(self):
        """Test ImportError when tqdm is not available."""
        with patch('src.utils.progress.TqdmProgress', None):
            with self.assertRaises(ImportError) as cm:
                SimpleProgress(total=10)
            self.assertIn("tqdm is required", str(cm.exception))


if __name__ == "__main__":
    unittest.main()
