# Copyright 2018 Google LLC
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     https://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

def small_values():
    top = 11
    for n in range(top):
        for k in range(n+1):
            yield f"n = {n}, k = {k}", n, k

def power10_values():
    ptop = 9
    klim = {}
    for pn in range(ptop):
        for pk in range(pn + 1):
            yield f"n = 10^{pn}, k = 10^{pk}", 10**pn, 10**pk

def power2_values():
    ptop = 28
    klim = {}
    for pn in range(ptop):
        for pk in range(pn + 1):
            yield f"n = 2^{pn}, k = 2^{pk}", 2**pn, 2**pk

def fib(m):
    a, b = 0, 1
    while a < m:
        yield a
        a, b = b, a + b

def fib_values():
    ptop = 1E9
    klim = {}
    for pn, n in enumerate(fib(ptop)):
        for pk, k in enumerate(fib(n + 1)):
            yield f"n = F_{pn} = {n}, k = F_{pk} = {k}", n, k

def fib1e8_values():
    pn, n = 40, 102334155
    for pk, k in enumerate(fib(n + 1)):
        yield f"n = F_{pn} = {n}, k = F_{pk} = {k}", n, k

def fib7e8_values():
    pn, n = 44, 701408733
    for pk, k in enumerate(fib(n + 1)):
        yield f"n = F_{pn} = {n}, k = F_{pk} = {k}", n, k

def fib3e9_values():
    pn, n = 47, 2971215073
    for pk, k in enumerate(fib(n + 1)):
        yield f"n = F_{pn} = {n}, k = F_{pk} = {k}", n, k

def fib3e9linear_values():
    pn, n = 47, 2971215073
    for k in range(0,n,n//20):
        yield f"n = F_{pn} = {n}, k = {k}", n, k

def smalllinear_values():
    n = 1000
    for k in range(1,n,n//20):
        yield f"n = {n}, k = {k}", n, k

def somefib3e9_values():
    pn, n = 47, 2971215073
    for pk, k in enumerate(fib(n + 1)):
        if pk>=pn-3:
            yield f"n = F_{pn} = {n}, k = F_{pk} = {k}", n, k

def fib3e9midk_values():
    pn, n = 47, 2971215073
    pk, k = 23, 46368
    yield f"n = F_{pn} = {n}, k = F_{pk} = {k}", n, k

def fib3e9lowk_values():
    pn, n = 47, 2971215073
    pk, k = 10, 89
    yield f"n = F_{pn} = {n}, k = F_{pk} = {k}", n, k

def fib3e9highk_values():
    pn, n = 47, 2971215073
    pk, k = 44, 1134903170
    yield f"n = F_{pn} = {n}, k = F_{pk} = {k}", n, k

def fib7e8top_values():
    pn, n = 44, 701408733
    pk, k = 44, 701408733
    yield f"n = F_{pn} = {n}, k = F_{pk} = {k}", n, k

def fib3e9top_values():
    pn, n = 47, 2971215073
    pk, k = 47, 2971215073
    yield f"n = F_{pn} = {n}, k = F_{pk} = {k}", n, k

def largen_values():
    n = 10_000_000
    for k in range(0, n+1, 100_000):
        yield f"n = {n}, k = {k}", n, k

def mylargen_values():
    n = 102334155# F_40
    rrange=100
    for i in range(21):
        k=int(n*rrange**(i/20-1))
        yield f"n = {n}, k = {k}", n, k

def iter_values(names):
    done = set()
    for name in names:
        for descrip, n, k in globals()[f"{name}_values"]():
            if (n, k) in done:
                print(f"skipping {descrip}, already done")
            else:
                yield descrip, n, k
                done.add((n, k))
