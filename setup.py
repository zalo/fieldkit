"""Adds the compiled core to the package. Everything else is in pyproject.toml, and the compilation itself in native/make.py."""
import sys
from pathlib import Path
from setuptools import Distribution, setup
from setuptools.command.bdist_wheel import bdist_wheel
from setuptools.command.build_py import build_py

ROOT = Path(__file__).resolve().parent; sys.path.insert(0, str(ROOT / "native")); import make   # noqa: E402


class Compiled(Distribution):
    def has_ext_modules(self): return True   # so that the wheel belongs to one platform


class Build(build_py):
    def run(self):
        super().run(); to = Path(self.build_lib)
        if getattr(self, "editable_mode", False): make.build(ROOT / "native/libfieldkit.so", ROOT / "native/libbrepsdf.so")   # where a checkout looks for them
        else: make.build(to / "fieldkit/libfieldkit.so", to / "cadsdf/libbrepsdf.so")


class Wheel(bdist_wheel):
    def get_tag(self): return "py3", "none", super().get_tag()[2]   # loaded with ctypes, so any Python will do


setup(distclass=Compiled, cmdclass={"build_py": Build, "bdist_wheel": Wheel})
