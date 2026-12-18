import os
import unittest
from unittest.mock import patch

from prance.pager import LogPager, Pager, pager_from_env


class PagerFromEnvTest(unittest.TestCase):

    def test_logs_only_without_pushover_keys(self):
        with patch.dict(os.environ, {}, clear=True):
            self.assertIsInstance(pager_from_env(), LogPager)

    def test_uses_pushover_with_both_keys(self):
        with patch.dict(os.environ, {'PUSHOVER_APP_TOKEN': 'app', 'PUSHOVER_USER_KEY': 'user'}, clear=True):
            self.assertIsInstance(pager_from_env(), Pager)

    def test_refuses_half_a_configuration(self):
        with patch.dict(os.environ, {'PUSHOVER_APP_TOKEN': 'app'}, clear=True):
            with self.assertRaises(AssertionError):
                pager_from_env()


if __name__ == '__main__':
    unittest.main()
