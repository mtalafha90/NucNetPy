# NucNetPy

[![CI](https://github.com/mtalafha90/NucNetPy/actions/workflows/ci.yml/badge.svg)](https://github.com/mtalafha90/NucNetPy/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20756797.svg)](https://doi.org/10.5281/zenodo.20756797)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)

**NucNetPy** is a pure-Python package for modelling nuclear reaction networks
in astrophysics. It reads JINA/libnucnet XML files and uses NumPy and SciPy
to calculate reaction rates and flows, solve nuclear statistical equilibrium
(NSE), and evolve abundances in one or more zones.

NucNetPy implements workflows from [NucNet Tools](https://sourceforge.net/projects/nucnet-tools/)
without requiring the original C/C++ software.

## Installation

Use Python 3.10 or later. The following commands install NucNetPy and its
core dependencies.

```bash
git clone https://github.com/mtalafha90/NucNetPy.git
cd NucNetPy
python -m pip install -e .
nucnetpy --help
```

## Inspect a reaction network

With your JINA XML files in the working directory, load the network and
print the mass fractions of the five most abundant nuclides in the first
zone. The mass fraction is the mass number `A` times the abundance `Y`.

```python
from nucnetpy import read_jina_xml

net = read_jina_xml("nuclides.xml", "reaction_data.xml", zones_xml="zone.xml")
zone = net.zone(0)

fractions = {
    name: net.species[name].a * y
    for name, y in zone.abundances.items()
    if net.species.get(name)
}
for name in sorted(fractions, key=fractions.get, reverse=True)[:5]:
    print(f"{name:8s} {fractions[name]:.6e}")
```

To start without XML files, install the notebook dependencies with
`python -m pip install -e ".[notebook]"` and follow the
[first tutorial](https://github.com/mtalafha90/NucNetPy/blob/main/notebooks/README.md)
to build a three-species network by hand.

## Documentation

- [User manual (PDF)](https://github.com/mtalafha90/NucNetPy/blob/main/docs/manual/nucnetpy-manual.pdf) covers the Python API, command-line tools, and how to verify calculations.
- [NucNet Tools guide](docs/README.md) maps existing workflows to NucNetPy.
- [Changelog](CHANGELOG.md) lists releases and version-specific DOIs.

## Citation and license

Please cite Mohammed H. Talafha and Nidal M. Ershaidat,
*NucNetPy* ([Zenodo DOI](https://doi.org/10.5281/zenodo.20756797),
[citation metadata](CITATION.cff)). Acknowledge NucNet Tools/libnucnet
and the nuclear data sources used in your calculations.

NucNetPy is licensed under [GPL-3.0-or-later](LICENSE).
Check the terms of your nuclear data files before redistributing them.
