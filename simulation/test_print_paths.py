"""Small deterministic checks; run `python3 simulation/test_print_paths.py`."""
from io import BytesIO
from unittest import TestCase, main

from check_print_paths import analyze


def slice_text(*moves):
    return BytesIO(('G90\nM83\n;WIDTH:0.40\n' + ''.join(
        f';Z:{(i+1)*0.2:.2f}\n{line}\n' for i, line in enumerate(moves))).encode())


ROOT = 'G1 X0 Y0\nG1 X1 E0.2'
ISLAND = 'G1 X3 Y0\nG1 X4 E0.2'
LINK = 'G1 X0 Y0\nG1 X4 E0.8'


class PrintPaths(TestCase):
    def test_inherited_until_join(self):
        _, starts, _ = analyze(slice_text(ROOT, ROOT+'\n'+ISLAND, ROOT+'\n'+ISLAND, LINK, ROOT), .45, True)
        self.assertEqual(len(starts), 1)
        self.assertEqual(starts[0].layers, 2)
        self.assertAlmostEqual(starts[0].gap, 1.6)
        self.assertEqual(starts[0].end, 'joins Z=0.8')

    def test_lateral_attachment_order(self):
        for first, second, late in ((LINK, ISLAND, 0), (ISLAND, LINK, 1)):
            stats, starts, _ = analyze(slice_text(ROOT, first+'\n'+second, ROOT), .45, True)
            self.assertFalse(starts)
            self.assertEqual(stats['other'].missing, 1)
            self.assertEqual(stats['other'].late, late)

    def test_extrusion_reset_and_width(self):
        # At a 0.5 mm gap the 0.4 and 0.6 mm beads just meet. Wipe isn't plastic.
        last = 'M82\nG92 E0\n;WIDTH:0.60\nG0 X1.5\nG1 X2 E1\nG1 X4 E0.9'
        _, starts, end = analyze(slice_text(ROOT, last), .45, True)
        self.assertFalse(starts)
        self.assertEqual(len(end.lines), 1)

    def test_bad_input(self):
        with self.assertRaises(ValueError):
            analyze(slice_text(ROOT, 'G2 X3 Y5 E1'), .45)


if __name__ == '__main__':
    main()
