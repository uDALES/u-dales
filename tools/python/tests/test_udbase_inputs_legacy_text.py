import os
import tempfile
import unittest
from unittest import mock

import numpy as np

from udbase_inputs.legacy_text import LegacyText, parse_int, parse_real


_TMP = tempfile.TemporaryDirectory()


def tearDownModule():
    _TMP.cleanup()


def _file(text):
    fd, p = tempfile.mkstemp(dir=_TMP.name)
    os.write(fd, text.encode())
    os.close(fd)
    return p


class TestParse(unittest.TestCase):
    def test_reals(self):
        for tok, val in [("1.5d0", 1.5), ("1.5D+2", 150.0), (".5", 0.5), ("3.", 3.0),
                         ("0.1", 0.1), ("-2.5E-3", -2.5e-3)]:
            self.assertEqual(parse_real(tok), val)

    def test_real_rejects_non_fortran(self):
        for tok in ("nan", "inf", "1_0", "0x1", "", "1.5f"):
            with self.assertRaises(ValueError):
                parse_real(tok)

    def test_real_rejects_overflow_to_inf(self):
        with self.assertRaises(ValueError):
            parse_real("1e400")

    def test_int_rejects_int32_overflow(self):
        self.assertEqual(parse_int("2147483647"), 2147483647)
        with self.assertRaises(ValueError):
            parse_int("2147483648")

    def test_int_admits_int32_min(self):
        self.assertEqual(parse_int("-2147483648"), -2**31)
        with self.assertRaises(ValueError):
            parse_int("-2147483649")

    def test_int_rejects_real_text(self):
        self.assertEqual(parse_int("-12"), -12)
        with self.assertRaises(ValueError):
            parse_int("1.0")


class TestLegacyText(unittest.TestCase):
    def test_extra_columns_discarded(self):
        r = LegacyText(_file("# h1\n# h2\n1.0 2.0 3.0 4.0\n5.0 6.0\n"))
        r.skip_lines(2)
        self.assertEqual(r.read("rr"), [1.0, 2.0])
        self.assertEqual(r.read("rr"), [5.0, 6.0])

    def test_continues_onto_next_record(self):
        r = LegacyText(_file("1 2\n3\n4\n"))
        self.assertEqual(r.read("iii"), [1, 2, 3])
        self.assertEqual(r.read("i"), [4])

    def test_rejects_unexpected_syntax(self):
        for text in ("1,2\n", "3*1\n", "1 /\n", "1.0 2\n"):
            with self.assertRaises(ValueError):
                LegacyText(_file(text)).read("ii")

    def test_error_names_file_and_line(self):
        p = _file("1 2\n3 x\n")
        r = LegacyText(p)
        r.read("ii")
        with self.assertRaisesRegex(ValueError, f"{p}:2:"):
            r.read("ii")

    def test_eof_names_file(self):
        p = _file("1\n")
        with self.assertRaisesRegex(EOFError, os.path.basename(p)):
            LegacyText(p).read("ii")

    def test_skip_lines_eof(self):
        with self.assertRaises(EOFError):
            LegacyText(_file("a\n")).skip_lines(2)

    def test_read_n_fast_and_slow_agree(self):
        n = 1000
        lines = [f"{i} {i*0.1!r} {i+1} {i*1e-3:.6f}\n" for i in range(n)]
        fast = LegacyText(_file("".join(lines))).read_n(n, "irir")
        self.assertEqual(fast[0].dtype, np.int32)
        self.assertEqual(fast[1].dtype, np.float64)
        self.assertTrue(np.array_equal(fast[1], np.array([float(repr(i * 0.1)) for i in range(n)])))
        # Split one record over two lines so the fast path cannot apply.
        split = lines[:]
        split[500] = f"500 {500*0.1!r}\n{501} {500*1e-3:.6f}\n"
        split[501] = ""
        split_text = "".join(split)
        # record 500 now reads "500 50.0 501 0.5" and record 501 is "502..." etc.
        r = LegacyText(_file(split_text))
        slow = r.read_n(n - 1, "irir")
        ref_reader = LegacyText(_file(split_text))
        ref = [ref_reader.read("irir") for _ in range(n - 1)]
        for j in range(4):
            self.assertTrue(np.array_equal(slow[j], np.array([row[j] for row in ref])))
        self.assertEqual(r.lineno, ref_reader.lineno)
        # And the untouched prefix equals the fast result.
        for j in range(4):
            self.assertTrue(np.array_equal(slow[j][:500], fast[j][:500]))

    def test_read_n_advances_cursor_and_handles_d_and_extra_columns(self):
        r = LegacyText(_file("1 1.5d0 9 9\n2 2.5D+0 9\n3 3.5 9\ntail\n"))
        a = r.read_n(3, "ir")
        self.assertEqual(a[0].tolist(), [1, 2, 3])
        self.assertEqual(a[1].tolist(), [1.5, 2.5, 3.5])
        self.assertEqual(r.lineno, 4)

    def test_read_n_rejects_real_in_int_column(self):
        with self.assertRaises(ValueError):
            LegacyText(_file("1 2.0\n2.0 3.0\n")).read_n(2, "ir")

    def test_read_n_blank_line_skipped_like_read(self):
        r = LegacyText(_file("1 2.0\n\n3 4.0\n"))
        a = r.read_n(2, "ir")
        self.assertEqual(a[0].tolist(), [1, 3])

    def test_read_n_eof(self):
        with self.assertRaises(EOFError):
            LegacyText(_file("1 2.0\n")).read_n(2, "ir")

    def test_read_n_leading_blank_line_is_silent_under_warnings_as_errors(self):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            a = LegacyText(_file("\n1 2.0\n")).read_n(1, "ir")
        self.assertEqual((a[0].tolist(), a[1].tolist()), ([1], [2.0]))

    def test_read_n_too_many_requested_raises_before_allocating(self):
        p = _file("1 2.0\n")
        with mock.patch("udbase_inputs.legacy_text.np.empty",
                        side_effect=AssertionError("allocated before the EOF check")):
            with self.assertRaisesRegex(EOFError, f"{p}:"):
                LegacyText(p).read_n(10**9, "ir")

    def test_read_n_uses_fast_path(self):
        r = LegacyText(_file("".join(f"{i} {i*0.5}\n" for i in range(50))))
        with mock.patch.object(LegacyText, "read", side_effect=AssertionError("slow path used")):
            a = r.read_n(50, "ir")
        self.assertEqual(a[0].tolist(), list(range(50)))

    def test_read_n_crosses_chunk_boundary(self):
        n = 25
        text = "".join(f"{i} {i*0.5}\n" for i in range(n))
        with mock.patch("udbase_inputs.legacy_text._CHUNK", 10):
            r = LegacyText(_file(text))
            with mock.patch.object(LegacyText, "read", side_effect=AssertionError):
                a = r.read_n(n, "ir")
        self.assertEqual(a[0].tolist(), list(range(n)))
        self.assertEqual(a[1].tolist(), [i * 0.5 for i in range(n)])
        self.assertEqual(r.lineno, n + 1)

    def test_read_n_forbidden_char_in_header_does_not_poison_data(self):
        r = LegacyText(_file("# a, b / c\n" + "".join(f"{i} 1.5\n" for i in range(5))))
        r.skip_lines(1)
        with mock.patch.object(LegacyText, "read", side_effect=AssertionError):
            self.assertEqual(r.read_n(5, "ir")[0].tolist(), list(range(5)))

    def test_read_n_negative(self):
        with self.assertRaises(ValueError):
            LegacyText(_file("1\n")).read_n(-1, "i")

    def test_read_int32_overflow_names_line(self):
        p = _file("1\n99999999999\n")
        r = LegacyText(p)
        r.read("i")
        with self.assertRaisesRegex(ValueError, f"{p}:2:"):
            r.read("i")

    def test_read_real_overflow_names_line(self):
        p = _file("1e400\n")
        with self.assertRaisesRegex(ValueError, f"{p}:1:"):
            LegacyText(p).read("r")

    def test_file_without_trailing_newline_and_crlf(self):
        r = LegacyText(_file("1 2.0\r\n3 4.0"))
        self.assertEqual(r.read_n(2, "ir")[0].tolist(), [1, 3])

    def test_count_until_failure(self):
        r = LegacyText(_file("# h\n1 2 3\n4 5 6\n\n"))
        r.skip_lines(1)
        self.assertEqual(r.count_until_failure("iii"), 2)

    def test_find_marker(self):
        r = LegacyText(_file("# header\n# 3600.0\n1 2\n#  7200\n"))
        r.skip_lines(1)
        self.assertEqual(r.find_marker("r"), [3600.0])
        self.assertEqual(r.find_marker("r"), [7200.0])
        with self.assertRaises(EOFError):
            r.find_marker("r")

    def test_find_marker_skips_comment_text_but_rejects_lone_hash(self):
        r = LegacyText(_file("# some header\n# 5\n"))
        self.assertEqual(r.find_marker("r"), [5.0])
        p = _file("#\n# 5\n")
        with self.assertRaisesRegex(ValueError, f"{p}:1:"):
            LegacyText(p).find_marker("r")


if __name__ == "__main__":
    unittest.main()
