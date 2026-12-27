import unittest

import pandas as pd

from olm.loggers.loggerScripts import joinAndResampleLoggers


class TestJoinAndResampleLoggers(unittest.TestCase):
    def setUp(self):
        self.index = pd.date_range('2020-01-01', periods=4, freq='30min')
        self.depth = pd.Series([1., 3., 4., 6.], index=self.index, name='depth')
        self.hourly = pd.date_range('2020-01-01', periods=2, freq='h')

    def test_series_first_and_frame_second(self):
        temp = pd.DataFrame({'temp': [10., 12., 14., 16.]}, index=self.index)
        result = joinAndResampleLoggers([self.depth, temp], 'h')
        expected = pd.DataFrame({'depth': [2., 5.], 'temp': [11., 15.]},
                                index=self.hourly)
        pd.testing.assert_frame_equal(result, expected)

    def test_unnamed_series_and_repeated_calls(self):
        data = self.depth.rename(None)
        single = joinAndResampleLoggers([data], 'h')
        expected = pd.DataFrame({0: [2., 5.]}, index=self.hourly)
        pd.testing.assert_frame_equal(single, expected)
        joined = joinAndResampleLoggers([data, data * 2], 'h')
        expected[1] = [4., 10.]
        pd.testing.assert_frame_equal(joined, expected)

    def test_dictionary_suffixes_preserve_original_names(self):
        frame = self.depth.to_frame()
        result = joinAndResampleLoggers(
            {'a': frame, 'b': self.depth}, 'h', suffixes={'a': 'up', 'b': 'down'})
        expected = pd.DataFrame({'depth_up': [2., 5.], 'depth_down': [2., 5.]},
                                index=self.hourly)
        pd.testing.assert_frame_equal(result, expected)
        self.assertEqual(self.depth.name, 'depth')
        self.assertEqual(list(frame.columns), ['depth'])

    def test_unnamed_dictionary_series_use_keys_and_interpolate(self):
        data = self.depth.rename(None).iloc[[0, 2, 3]]
        result = joinAndResampleLoggers({'up': data, 'down': data * 2},
                                        '30min', interpolate=True, limit=1)
        expected = pd.DataFrame({'up': [1., 2.5, 4., 6.], 'down': [2., 5., 8., 12.]},
                                index=self.index)
        pd.testing.assert_frame_equal(result, expected)

    def test_outer_join_with_duplicate_series_names_and_list_suffixes(self):
        result = joinAndResampleLoggers(
            [self.depth.iloc[:2], self.depth.iloc[2:]], 'h',
            suffixes=['up', 'down'], how='outer')
        expected = pd.DataFrame({'depth_up': [2., float('nan')],
                                 'depth_down': [float('nan'), 5.]},
                                index=self.hourly)
        pd.testing.assert_frame_equal(result, expected, check_freq=False)
