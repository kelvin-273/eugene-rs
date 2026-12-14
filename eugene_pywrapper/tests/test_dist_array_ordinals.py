"""Run with an installed eugene_pywrapper extension using unittest discovery."""

import unittest

import eugene_pywrapper as eugene


to_ordinal = eugene.utils.to_ordinal
from_ordinal = eugene.utils.from_ordinal


class DistArrayOrdinalTests(unittest.TestCase):
    def test_known_order_across_lengths(self):
        arrays = [
            [0],
            [0, 1],
            [0, 1, 0],
            [0, 1, 2],
            [0, 1, 0, 1],
            [0, 1, 0, 2],
            [0, 1, 2, 0],
            [0, 1, 2, 1],
            [0, 1, 2, 3],
        ]
        for ordinal, xs in enumerate(arrays, start=1):
            with self.subTest(xs=xs):
                self.assertEqual(to_ordinal(xs), ordinal)
                self.assertEqual(from_ordinal(ordinal), xs)

    def test_round_trip_ordinals(self):
        for ordinal in [*range(1, 10001), 2**64, 10**100]:
            self.assertEqual(to_ordinal(from_ordinal(ordinal)), ordinal)

    def test_large_array_and_length_boundary(self):
        xs = list(range(30))
        ordinal = to_ordinal(xs)
        self.assertIsInstance(ordinal, int)
        self.assertGreater(ordinal, 2**64)
        self.assertEqual(from_ordinal(ordinal), xs)
        self.assertEqual(from_ordinal(ordinal + 1), [i % 2 for i in range(31)])

    def test_invalid_arrays(self):
        for xs in [[], [1], [0, 0], [0, 2], [0, 1, 3], [0, 1, 1], [7, 3, 7]]:
            with self.subTest(xs=xs), self.assertRaises(ValueError):
                to_ordinal(xs)

    def test_nonpositive_ordinals(self):
        for ordinal in [0, -1, -(10**100)]:
            with self.subTest(ordinal=ordinal), self.assertRaises(ValueError):
                from_ordinal(ordinal)

    def test_invalid_types(self):
        for ordinal in [1.5, "1", None]:
            with self.subTest(ordinal=ordinal), self.assertRaises(TypeError):
                from_ordinal(ordinal)
        with self.assertRaises(OverflowError):
            to_ordinal([0, -1])


if __name__ == "__main__":
    unittest.main()
