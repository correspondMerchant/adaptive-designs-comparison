# Third-party notices

The code in this repository is under the MIT License (see `LICENSE`). Some files are translations of code by other authors, or follow published code. This file names the sources, their licenses and the files.

No file of another project is shipped here unchanged, and no third-party package is shipped.

## 1. Code translated from other projects

### Model_Size_Selection (ISIDLSHTM), MIT License

Source: https://github.com/ISIDLSHTM/Model_Size_Selection (Python).
Paper: Benest J, et al. Vaccines 2022, 10:756.

Files here that hold translated code (response curves, pseudo-data, softmax dose choice, dose window, model weights and simulation scenarios of the continual, three-stage and even-spread designs):

- `designs/base/continual.R`
- `designs/base/continual_v2.R`
- `designs/v3/threestage_continual_v3.R`
- `designs/base/accept_continual.R` (the setting of the paper)
- `one_drug/v6_bqd_continual/src/fast6b.c` (function `next_cont`)

### CoBeDOA (ISIDLSHTM), MIT License

Source: https://github.com/ISIDLSHTM/CoBeDOA (Python).
Paper: Benest J, et al. Vaccines 2022, 10:1838.

Files here that hold translated code (kernel, update, Thompson draws, utilities and scenario curves of the correlated Beta design):

- `designs/base/cobe.R`
- `designs/v3/cobe_v3.R`
- `designs/base/cobe_env.R`
- `designs/base/accept_cobe.R` (the setting of the paper)

### License of both projects

```
MIT License

Copyright (c) 2022 ISIDLSHTM

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

### SciPy 1.4.1, BSD 3-Clause License

Source: https://github.com/scipy/scipy/blob/v1.4.1/scipy/optimize/optimize.py, function `fmin` (Nelder-Mead).

Files here that hold a translation of this optimizer:

- `designs/base/continual.R` (function `ms_nm`), also used by `designs/base/continual_v2.R` and `designs/v3/threestage_continual_v3.R`
- `one_drug/v3/src/ms_nm.c`
- `one_drug/v6_bqd_continual/src/fast6b.c` (function `nm`)

```
Copyright (c) 2001-2002 Enthought, Inc.  2003-2019, SciPy Developers.
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions
are met:

1. Redistributions of source code must retain the above copyright
   notice, this list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above
   copyright notice, this list of conditions and the following
   disclaimer in the documentation and/or other materials provided
   with the distribution.

3. Neither the name of the copyright holder nor the names of its
   contributors may be used to endorse or promote products derived
   from this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

The module `optimize.py` also carries this notice:

```
# ******NOTICE***************
# optimize.py module by Travis E. Oliphant
#
# You may copy and use this module as you see fit with no
# guarantee implied provided you keep this notice in all copies.
# *****END NOTICE************
```

## 2. Designs that follow published code without a stated license

The files below were written anew for this study. They follow the published method and the steps of the authors' public code. At the time of writing, the two repositories state no license.

### Quasi-likelihood design

Paper: Tian F, Lin R, Wang L, Yuan Y. Statistical Methods in Medical Research 2024, doi 10.1177/09622802241239268.
Code of the authors: https://github.com/FTBIOS666/Bayesian-quasi-likelihood-dose-ranging-design

- `designs/base/bqd.R`
- `designs/v3/bqd_v3.R`
- `one_drug/v6_bqd_continual/src/fast6b.c` (functions `bqd_an6` and `poc6`)

### Design of Jimenez and Tighiouart for two drugs

Paper: Jimenez JL, Tighiouart M. Journal of the Royal Statistical Society Series C 2022, doi 10.1111/rssc.12598.
Code of the authors: https://github.com/jjimenezm1989/Phase-I-II-design-combining-two-cytotoxics

- `designs/base/ewoc2.R`
- `designs/base/ewoc2_v2.R`
- `designs/v3/ewoc2_2d_v3.R`
- `designs/v3/ewoc2_fast_2d_v3.c`
- `designs/v4/ewoc2_2d_v4.R`
- `two_drugs/v5/ewoc2_2d_v5.R`
- `two_drugs/v4/check_ewoc2_paper_v4.R`

## 3. Public domain algorithm

The random-number generator in `one_drug/v6_bqd_continual/src/fast6b.c` is xoshiro256** with the splitmix64 seeding of David Blackman and Sebastiano Vigna (https://prng.di.unimi.it), which its authors placed in the public domain.

## 4. R packages that are called but not shipped

`DEPENDENCIES.md` lists them with their versions and licenses.
