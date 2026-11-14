"""Run with an installed eugene_pywrapper extension using unittest discovery."""

import unittest

import eugene_pywrapper as eugene


solve = eugene.min_cross.distribute_astar.breeding_program_distribute_anytime_python


class AnytimeDistributeTests(unittest.TestCase):
    def test_iterator_and_schedule_conversion(self):
        search = solve([0, 1, 0, 2, 0, 1, 0], weight=10.0)
        self.assertIs(iter(search), search)
        schedules = list(search)
        self.assertTrue(schedules)
        self.assertTrue(all(isinstance(s, eugene.PyCrossingSchedule) for s in schedules))
        costs = [s.crossings() for s in schedules]
        self.assertTrue(all(b < a for a, b in zip(costs, costs[1:])))
        self.assertEqual(costs[-1], 5)
        self.assertTrue(all(s.__getstate__()[0] == 7 for s in schedules))
        for _ in range(2):
            with self.assertRaises(StopIteration):
                next(search)

    def test_empty_and_target(self):
        self.assertEqual(list(solve([])), [])
        schedules = list(solve([7, 7, 7]))
        self.assertEqual(len(schedules), 1)
        self.assertEqual(schedules[0].crossings(), 0)

    def test_repeated_labels(self):
        schedule = list(solve([4, 4, 2, 2, 4], weight=1.0))[-1]
        self.assertEqual(schedule.crossings(), 3)
        self.assertEqual(schedule.__getstate__()[0], 5)

    def test_invalid_weights(self):
        for weight in [0.0, 0.9, -1.0, float("nan"), float("inf")]:
            with self.subTest(weight=weight), self.assertRaises(ValueError):
                solve([0, 1], weight=weight)


if __name__ == "__main__":
    unittest.main()
