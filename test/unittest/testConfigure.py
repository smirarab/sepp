"""Tests for sepp.install.configure, which config_sepp runs to copy the
bundled tools, and the notice for them, into SEPP's home folder.
"""
import os
import tempfile
import unittest
from unittest import mock

from setuptools import Distribution

from sepp.install import configure

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
BUNDLED = os.path.join(REPO_ROOT, 'tools', 'bundled')
NOTICE_FILES = ['THIRD-PARTY-NOTICES.md', 'LICENSE-GPL-3.0.txt']


def _read(path):
    with open(path, 'rb') as fh:
        return fh.read()


class TestConfigSeppRun(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        # run() reads default.main.config and tools/ from the working folder.
        self.addCleanup(os.chdir, os.getcwd())
        os.chdir(REPO_ROOT)

        self.conf = configure.ConfigSepp(Distribution())
        self.conf.initopts(contained=True)
        # Set by hand: initpath() also writes home.path and the run_*.py
        # links, outside the temporary folder.
        self.conf.basepath = os.path.join(tmp.name, '.sepp')
        self.conf.configfile = os.path.join(self.conf.basepath, 'main.config')

    def test_run_installs_notice_and_gpl_text(self):
        self.conf.run()

        dest = self.conf.get_tools_dest()
        for name in NOTICE_FILES:
            installed = os.path.join(dest, name)
            self.assertTrue(os.path.isfile(installed),
                            '%s is not installed in %s' % (name, dest))
            self.assertEqual(_read(installed),
                             _read(os.path.join(BUNDLED, name)))


class TestGetToolName(unittest.TestCase):
    def test_32bit_linux_is_refused(self):
        with mock.patch.object(configure.platform, 'system',
                               return_value='Linux'), \
                mock.patch.object(configure, 'sys', maxsize=2**31 - 1):
            with self.assertRaisesRegex(OSError, '32-bit'):
                configure.get_tool_name('pplacer', True)

    def test_tool_names(self):
        with mock.patch.object(configure.platform, 'system',
                               return_value='Darwin'):
            self.assertEqual(configure.get_tool_name('pplacer', True),
                             'pplacer')
        with mock.patch.object(configure.platform, 'system',
                               return_value='Linux'), \
                mock.patch.object(configure, 'sys', maxsize=2**63 - 1):
            self.assertEqual(configure.get_tool_name('pplacer', True),
                             'pplacer-64')
            self.assertEqual(configure.get_tool_name('pplacer', False),
                             'pplacer')


if __name__ == '__main__':
    unittest.main()
