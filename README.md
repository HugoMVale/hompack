# hompack

[![Test](https://github.com/HugoMVale/hompack/actions/workflows/test_gcc.yml/badge.svg)](https://github.com/HugoMVale/hompack/actions)
[![codecov](https://codecov.io/gh/HugoMVale/hompack/graph/badge.svg?token=iaVkdNeKJj)](https://codecov.io/gh/HugoMVale/hompack)
[![Language](https://img.shields.io/badge/-Fortran-734f96?logo=fortran&logoColor=white)](https://github.com/topics/fortran)

## Description

`hompack` is a package for finding zeros or fixed points of nonlinear systems using globally convergent probability-one homotopy algorithms.

## History

The first version of the library, named HOMPACK, was originally released in 1987 [^1], and the last "official" update, named HOMPACK90, dates from 1997 [^2].

`hompack` is (will be) a modernization of the HOMPACK90 code [^3], intended to make the library easier to use and maintain. The library provides six solver methods (`df`, `nf`, `qf`, `ds`, `ns`, and `qs`) and the table below tracks their modernization progress:

| Change                                                             | `df` | `nf` | `qf` | `ds` | `ns` | `qs` |
|:-------------------------------------------------------------------|:----:|:----:|:----:|:----:|:----:|:----:|
| Fixed-form (`.f`) to free-form (`.f90`)                            | ✅   | ✅  | ✅  | ✅  | ✅  | ✅  |
| Upper case to lower case                                           | ✅   | ✅  | ✅  | ✅  | ✅  | ✅  |
| Modularization                                                     | ✅   | ✅  | ✅  | ✅  | ✅  | ✅  |
| Removal of `DATA` statements, labeled do loops, and (most) `goto`s | ✅   | ✅  | ✅  | ✅  | ✅  | ✅  |
| Addition of `intent(in/out)` to all procedures                     | ✅   | ✅  | ✅  | ✅  | ✅  | ✅  |
| C API                                                              | ✅   | ✅  | ✅  | ✅  | ✅  | ✅  |

Project-wide modernization items:

* ✅ Addition of explicit interfaces to BLAS/LAPACK routines.
* ✅ Automatic code documentation with FORD.
* ✅ Python bindings, available in the companion repo [hompack-python](https://github.com/HugoMVale/hompack-python).

|    Version    | Year |   Standard   |
|:-------------:|:----:|:------------:|
|  hompack      | 202x | Fortran 2018 |
|  HOMPACK90    | 1997 |  FORTRAN 90  |
|  HOMPACK      | 1987 |  FORTRAN 77  |

## Solvers

The modernized solvers share the same interface, so switching between them only changes the
names of the types (in C, of the functions) and the settings in the configuration.

An initialized solver can `solve` any number of times, from different starting points or with
different parameter vectors, and `restart` continues a solve that ran out of steps or could not
meet the tolerances. A solver never modifies its configuration: when it has to relax the
tolerances, the result reports the bounds in `rtol_min` and `atol_min`.

In Fortran, everything a program needs is provided by the module `hompack` (`use hompack`). The
other modules of the library are internal.

* `nf` (normal flow) predicts a point along the zero curve and corrects it with Newton iterations. It is the faster one.
* `qf` (augmented Jacobian matrix) also predicts and corrects, but with quasi-Newton iterations that update an approximation of the Jacobian instead of evaluating it at every iteration. It usually evaluates the Jacobian only about once per step, so it suits problems whose Jacobian is expensive.
* `df` (ordinary differential equation) integrates the differential equation that defines the curve. It is generally more robust, but may be slower by a factor of two.

For large systems with a sparse Jacobian, `ns`, `qs` and `ds` are the same methods with a sparse linear solver, and use the same configurations. The exception is the corrector of `qs`, which evaluates the Jacobian at every iteration, like `ns`. They take the sparsity pattern of the Jacobian at initialization (`row_ptr` and `col_ind`, in compressed sparse row format; indices start at 1 in Fortran, and at 0 in C), and the Jacobian callbacks only evaluate the nonzeros. Without these callbacks, the pattern is used to approximate the Jacobian with few function evaluations.

By default, the linear systems of the sparse solvers are solved with an LU factorization, which is robust and detects when the Jacobian loses rank. The alternative is the GMRES method with an ILU(0) preconditioner (`linear_solver=HOMPACK_LINEAR_ITERATIVE`), for large problems whose factors take too much memory or time. For discretized two-dimensional problems, the factorization is usually the faster one: with 22500 unknowns, it took 2 s instead of 27 s. In three dimensions it can be the opposite: with 8000 unknowns, 12 s instead of 0.3 s.

For curve tracking, `df` can use an additional callback, `rhoa`, which recomputes the parameter vector of the homotopy when the curve is restarted. Without it, the solution is typically less accurate than the requested tolerance.

## Build instructions

### Dependencies

`hompack` depends on a number of functions from BLAS and LAPACK.

The build configuration files provided with the code (see further below) assume a suitable BLAS/LAPACK library is locally installed. Alternatively, the subset of required functions is available in [./external](./external).

### With fpm

The easiest way to build/test the code and run the examples is by means of [`fpm`](https://fpm.fortran-lang.org/).

To build the library, do:

```sh
fpm build --profile release
```

To run the tests, do:

```sh
fpm test --profile release
```

To run the provided examples, do:

```sh
fpm run --example nf_zero_find --profile release
fpm run --example df_curve_track --profile release
fpm run --example qf_fixed_point --profile release
fpm run --example ns_zero_find --profile release
```

### With meson

First, setup the build:

```sh
meson setup builddir -Dbuild_tests=true
```

By default (`-Dblas_option=auto`), an installed BLAS/LAPACK is used, if found, and the bundled subset in [./external](./external) otherwise. To choose explicitly, use `-Dblas_option=openblas` or `-Dblas_option=refblas` (bundled reference BLAS/LAPACK):

```sh
meson setup builddir -Dblas_option=refblas
```

To build the libraries, do:

```sh
meson compile -C builddir
```

To run the tests, do:

```sh
meson test -C builddir
```

To build and run the Fortran and C examples, do:

```sh
meson setup builddir -Dbuild_examples=true
meson compile -C builddir
./builddir/example/nf_zero_find
./builddir/c/example/nf_zero_find_c
./builddir/example/df_curve_track
./builddir/c/example/df_curve_track_c
./builddir/example/qf_fixed_point
./builddir/c/example/qf_fixed_point_c
./builddir/example/ns_zero_find
./builddir/c/example/ns_zero_find_c
```

### Installation and supported interface

`meson install -C builddir` installs the library, the C header, the Fortran module files and the licence. The supported interfaces are the Fortran module `hompack` and the C API declared in `hompack.h`. The other `.mod` files, and the symbols of the internal `hompack_*` modules that the shared library necessarily exports, are implementation details and may change without notice.

## Licence

* The original `hompack` code is public domain.
* Modifications introduced in this project are covered under the MIT license.

### References

[^1]: Layne T. Watson, Stephen C. Billups, and Alexander P. Morgan. 1987. Algorithm 652: HOMPACK: a suite of codes for globally convergent homotopy algorithms. ACM Trans. Math. Softw. 13, 3 (Sept. 1987), 281–310. https://doi.org/10.1145/29380.214343

[^2]: Layne T. Watson, Maria Sosonkina, Robert C. Melville, Alexander P. Morgan, and Homer F. Walker. 1997. Algorithm 777: HOMPACK90: a suite of Fortran 90 codes for globally convergent homotopy algorithms. ACM Trans. Math. Softw. 23, 4 (Dec. 1997), 514–549. https://doi.org/10.1145/279232.279235

[^3]: Original source code from [Netlib](https://www.netlib.org/hompack/).
