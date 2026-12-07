from setuptools import setup, find_packages
import os

def read_version():
    with open(os.path.join("stctm", "__init__.py")) as f:
        for line in f:
            if line.startswith("__version__"):
                delim = '"' if '"' in line else "'"
                return line.split(delim)[1]

setup(
    name="stctm",
    version=read_version(),
    packages=find_packages(),
    include_package_data=True,
    package_data={"stctm": ["templates/*.toml"]},  # configuration file templates (stctm_init)
    entry_points={
        "console_scripts": [
            "stctm_TLS=stctm.cli.stctm_tls:main",
            "stctm_exotune=stctm.cli.stctm_exotune:main",  # ✅ added
            "stctm_init=stctm.cli.stctm_init:main",
        ],
    },
)
