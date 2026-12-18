import os
import platform
import sys

import shutil
from setuptools import Command, Distribution
import importlib.metadata
import argparse
from sepp import version

# The notice and the licence text for the bundled tools, installed with them.
NOTICE_FILES = ("THIRD-PARTY-NOTICES.md", "LICENSE-GPL-3.0.txt")


def get_tools_dir(where):
    platform_name = platform.system()
    if where is None:
        where = os.path.join("bundled", platform_name)
    path = os.path.join(os.getcwd(), "tools", where)
    if not os.path.exists(path):
        raise OSError("SEPP does not bundle tools for '%s' at this time!" %
                      platform_name)
    return path


def get_tool_name(tool, bits):
    if platform.system() == "Darwin" or not bits:  # MAC doesn't have 32/64
        return tool
    if sys.maxsize <= 2**32:
        raise OSError(
            "SEPP does not bundle tools for 32-bit Linux. Install HMMER and "
            "pplacer for your system, and set their paths in SEPP's "
            "main.config (see README.SEPP.md).")
    return "%s-64" % tool


class ConfigSepp(Command):
    """setuptools Command"""
    def initopts(self, contained=None):
        self.contained = contained
        self.configfile = None
        self.basepath = None
        self.version = version

    def initpath(self, name):
        if self.contained:
            self.configfile = os.path.expanduser(
                os.path.abspath(os.path.join(".sepp", name)))
            self.basepath = os.path.dirname(self.configfile)
        else:
            self.configfile = os.path.expanduser("~/.sepp/%s" % name)
            self.basepath = os.path.expanduser("~/.sepp")
        fp_home_path = 'home.path'
        with open(fp_home_path, 'w') as fo:
            fo.write(self.basepath)
            fo.close()

        # copy created home.path file to site-packages directory
        dist = importlib.metadata.distribution("sepp")
        target_dir = dist._path
        shutil.copy(fp_home_path, os.path.join(target_dir, fp_home_path))
        print(("\nCreating home.path file at %s to point to sepp original"
               "installation path, which is at %s") % (
                   os.path.join(target_dir, fp_home_path), self.basepath))

        # update the softlinks (run_sepp.py and run_upp.py) in
        # ./sepp-package/sepp/ such that they point to
        # the python "binaries" installed in PREFIX/bin/
        for binname in ['run_sepp.py', 'run_upp.py']:
            fp_link = os.path.abspath(os.path.join(
                self.basepath, '..', 'sepp-package', 'sepp', binname))
            fp_link_target = os.path.abspath(os.path.join(
                sys.prefix, 'bin', binname))
            if os.path.lexists(fp_link):
                os.unlink(fp_link)
            os.symlink(fp_link_target, fp_link)

    def get_tools_dest(self):
        return os.path.join(self.basepath, "bundled-v%s" % self.version)

    def copy_tool_to_lib(self, tool, where=None, bits=True):
        shutil.copy2(
            os.path.join(get_tools_dir(where), get_tool_name(tool, bits)),
            os.path.join(self.get_tools_dest(), tool))

    def initialize_options(self, contained=None):
        """init options"""
        self.initopts(contained)

    def finalize_options(self):
        """finalize options"""
        self.initpath("main.config")
        print("\nCreating main sepp config file at %s and tools at %s" % (
            self.configfile, self.basepath))

    def run(self):
        # Create the default config file
        if not os.path.exists(self.basepath):
            os.mkdir(self.basepath)
        if not os.path.exists(self.get_tools_dest()):
            os.mkdir(self.get_tools_dest())
        c = open("default.main.config")
        d = open(self.configfile, "w")
        for l1 in c:
            l1 = l1.replace("~", self.get_tools_dest())
            d.write(l1)
        d.close()

        # Copy tools to a bundled directory inside .sepp
        self.copy_tool_to_lib("guppy")
        self.copy_tool_to_lib("pplacer")
        self.copy_tool_to_lib("hmmalign")
        self.copy_tool_to_lib("hmmsearch")
        self.copy_tool_to_lib("hmmbuild")

        # The notice and the licence text travel with the tools
        for name in NOTICE_FILES:
            shutil.copy2(os.path.join(os.getcwd(), "tools", "bundled", name),
                         os.path.join(self.get_tools_dest(), name))


class ConfigUPP(ConfigSepp):
    """setuptools Command"""
    def initialize_options(self, contained=None):
        """init options"""
        self.initopts(contained=contained)

    def finalize_options(self):
        """finalize options"""
        self.initpath("upp.config")
        print("\nCreating main UPP config file at %s and tools at %s" % (
            self.configfile, self.basepath))

    def run(self):
        # Create the default config file
        c = open("default.main.config")
        d = open(self.configfile, "w")
        for l2 in c:
            l2 = l2.replace("~", self.get_tools_dest())
            d.write(l2)
        d.write(('\n[pasta]\n'
                 'path=run_pasta.py\nuser_options= --max-mem-mb=2000'))
        d.close()


def config_sepp(cmd=ConfigSepp, name="SEPP"):
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-c", "--contained",
        help=("Whether %s should be installed in a self-contained "
              "manner or on user's home") % name,
        action='store_true')
    args = parser.parse_args()

    dist = Distribution()
    conf = cmd(dist)
    conf.initialize_options(args.contained)
    conf.finalize_options()
    conf.run()


def config_upp():
    config_sepp(cmd=ConfigUPP, name="UPP")
