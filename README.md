# erfinv / ppnd

Implementation of "standard normal quantile" (ppnd) and "inverse error
function" (erfinv) based on [Wichura’s rational approximation of the
standard normal quantile](https://www.jstor.org/stable/2347330).

```text
                1           /  x + 1  \
erfinv(x) = --------- ppnd |  -------  |
             sqrt(2)        \    2    /
```

> [!NOTE]
> v0.1.0 was tested on an Intel Core i7 (x86-64). Test results may
> vary across hardware because floating-point operations can differ.

> [!NOTE]
> Go’s math library uses the v0.1.0 implementation for `erfinv`.

## Project structure

```text
.
|_ CMakeLists.txt
|_ erfinv/
|  |_ CMakeLists.txt
|  |_ erfinv.h
|  |_ erfinv.c
|_ ppnd/
|  |_ CMakeLists.txt
|  |_ ppnd.h
|  |_ ppnd.c
|_ test/
|  |_ CMakeLists.txt
|  |_ test_erfinv.cpp
|  |_ test_ppnd.cpp
|_ verification/
   |_ ppnd_f32/...
```

Using this library is straightforward:

**Copy the `.c` and `.h` files to your project.** Both the
implementations are self contained and should compile with
any reasonable C compiler.

**Or use CMake.** Add this to your `CMakeLists.txt`:

```cmake
add_subdirectory(path/to/ppnd ppnd)
add_subdirectory(path/to/erfinv erfinv)
target_link_libraries(your_target PRIVATE ppnd erfinv)
```

All the other files in this repo are to support testing
and verification of the implementation quality.

## Build this repository

From the repository root:

```sh
cmake -S . -B build                \
    -DCMAKE_BUILD_TYPE=Release     \
    -DERFINV_BUILD_TESTS=ON        \
    -DERFINV_BUILD_VERIFICATION=ON

cmake --build build

# Run tests
ctest --test-dir build --output-on-failure
```

You might want to change the `-D*` flags depending on your goals.

## Verification

> [!WARNING]
> Only `ppnd_f32` has been verified thoroughly.

For each float32 input p in (0, 1), we compute y = ppnd_f32(p) and
we want to bound how far y is from the exact (inf precision) value.

We use the following facts:
- ppnd is the inverse of the standard normal CDF
- The CDF and ppnd are both strictly increasing
- cdf(y) = 0.5 * erfc(-y / sqrt(2))
- MPFR has a high precision implementation of erfc

![](verification/ppnd_f32/error_demo.png)

Here is how we compute the error bound for the example above:
- start with a float32 value `p0` and float32 value `y0 = ppnd_f32(p0)`
- we want to determine how far `y0` is from the true value `y' = ppnd(p0)`
- we use the MPFR implementation of `cdf` to compute `p1 = cdf(y0)`
- notice that `p1 > p0` and since `ppnd` is an increasing function, we know that `y' < y0`
- we move closer to the true value by decreasing `y0`. `y1 = nextafterf(y0, -INFINITY)`
- using MPFR again, we determine `p2` which is again larger than `p0` so `y' < y1`
- repeating the same logic again, we compute `y2 = nextafter(y1, -INFINITY)`
- using MPFR again, we determine `p3` wihch is smaller than `p0` so `y' > y2`
- we have now bounded `y'`. `y2 < y' < y0`
- the distance between `y0` and `y2` is the error

To run this computation for all float32 values between 0 and 1 see
`verification/ppnd_f32/certify.c`. It is not particularly efficient and had
to be left running overnight on an 32G Apple M2 Pro machine. To visualize
the error we create bins of fp32 value and compute the max error for each
bin.

![](verification/ppnd_f32/ppnd_f32_errors.png)

A high level summary of this data is also shown below

```
Crossing-count histogram:
    0:              1 (0.000000%)
    1:    735,192,311 (69.009254%)
    2:    277,611,343 (26.058150%)
    3:     48,436,578 (4.546528%)
    4:      4,029,196 (0.378203%)
    5:         83,638 (0.007851%)
    6:            148 (0.000014%)
```
