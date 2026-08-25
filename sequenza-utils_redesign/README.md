[![codecov](https://codecov.io/bb/sequenzatools/sequenza-utils/branch/master/graph/badge.svg)](https://codecov.io/bb/sequenza_tools/sequenza-utils)
[![pypi](https://img.shields.io/pypi/v/sequenza-utils.svg)](https://pypi.python.org/pypi/sequenza-utils)
![pypi](https://img.shields.io/pypi/status/sequenza-utils.svg)
![license](https://img.shields.io/pypi/l/sequenza-utils.svg)
![pyversions](https://img.shields.io/pypi/pyversions/sequenza-utils.svg)
![implement](https://img.shields.io/pypi/implementation/sequenza-utils.svg)

![Sequenza_utils_logo](https://bytebucket.org/sequenzatools/icons/raw/324bd43ac4d10546b64b04c38d8c513e8420346d/png/sequenza-utils/sequenzapython_150.png)

Sequenza-utils
==============

Analysis of cancer sequencing samples, utilities for the R package sequenza

>The package uses external software that needs to be installed separately:
> HTSlib (including development headers) and `tabix`.
>
> In order to run the testing suite `samtools` and `bwa` >= 0.7.12 are required


Install
-------

**From Pypi**

```
pip install sequenza-utils
```

**From Sources**

```
git clone https://bitbucket.org/sequenzatools/sequenza-utils
cd sequenza-utils
python setup.py test
python setup.py install
```

**Build Native `sequenza_core`**

The primary preprocessing core is available as a pure C++ static library. Build it out-of-tree under `../ephemeral_build_testdata/`:

```bash
cmake --preset sequenza-core
cmake --build --preset sequenza-core
```

This produces:

```bash
../ephemeral_build_testdata/sequenza_utils_redesign_core_build/libsequenza_core.a
```


Docs
----

Documentation and more details are available at [Read the Docs](http://sequenza-utils.readthedocs.io)
