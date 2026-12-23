# Converting a NONMEM control file to OpenPMX (Expanded)

OpenPMX control files keep the NONMEM block layout, but the code inside the blocks is **C language**, not Fortran-like.  
The overall structure of your model carries over almost one-to-one; most of the work is small syntax changes.

---

## Overview mapping

| NONMEM | OpenPMX | Notes / extra options |
|---|---|---|
| `$PROB` | free text before the first `$` | Preamble is completely ignored by the translator |
| `$INPUT` | not needed | Variable names come from the CSV header; must be valid C identifiers |
| `$DATA` | `$DATA("file.csv")` | Optional; can also pass the file as the 2nd argument to `openpmx`. Supports per-record C preprocessing |
| `$SUBR ADVAN*` | `$ADVAN(method)` | Many more methods available (see Step 3) |
| `$PK` | `$IMODEL(param, …)` | Parameters listed in the header become struct fields |
| `$ERROR` | `$PREDICT(var, …)` | `Y` always available; extra vars appear in `.yhat` |
| `$THETA` | `$THETA` | Two syntaxes accepted (C-struct or NONMEM-style) |
| `$OMEGA` / `$OMEGABLOCK` | `$OMEGA` / `$OMEGABLOCK` / `$OMEGASAME` | Multiple blocks allowed; 0 or negative = FIXED |
| `$SIGMA` | `$SIGMA` | Parentheses optional |
| `$EST` / `$COV` / `$TABLE` … | `$MAIN` with function calls | `estimate()`, `covariance()`, `table()`, `vpc()`, `profile()`, `simulate()`, etc. |
| `$DES` | `$DIFFEQN` | Required only for ODE advancers |
| (none) | `$FUNCTIONS` | Arbitrary C helper functions |
| (none) | `$FILE("name")` | Writes side-files (e.g. graphics config) |

**General rules**

- The control file **must end with a newline**.
- Comments use C syntax (`//` or `/* … */`) and are stripped by `openpmxtran`.
- Arrays such as `THETA()`, `ETA()` and `A()` are **1-based** inside user code (NONMEM-compatible macros). Internally OpenPMX uses 0-based arrays.
- Portions of the control file are passed straight through to the C compiler; illegal syntax is reported by the compiler, not by OpenPMX itself.
- Control files may have any extension; examples conventionally use `.gr`.

---

## Step 1: `$PROB` becomes a preamble

```
$PROB    Schnider propofol
```
becomes simply

```
Schnider propofol
```

- There is no `$PROB` record.
- Anything before the first `$` marker is treated as a preamble and **completely ignored**.
- No comment markers are required.
- Useful place for a title, notes on the data, model history or version information.

---

## Step 2: remove `$INPUT`, rewrite `$DATA`

```
$INPUT   ID TIME DV AMT RATE EVID AGE WT HT M1F2 A1V2
$DATA    data.csv IGNORE=@
```
becomes

```c
$DATA("data.csv")
```

### Key differences and requirements

- Variable names are taken **directly from the CSV header row**. `$INPUT` is therefore redundant.
- Header names **must be valid C identifiers** (letters, digits, underscore; cannot start with a digit; no reserved words).
- The data file may be whitespace- or comma-separated.
- Values written as `.` become `NAN`.
- Blank lines are an error.
- The file **must end with a newline**.
- `IGNORE=@` (or any other IGNORE) is not needed
- Alternatively the `$DATA` block can be omitted entirely and the filename passed as the second argument to the `openpmx` script:

  ```sh
  ./openpmx model.gr data.csv
  ```

### Recognized / special columns

| Column | Meaning | Required |
|---|---|---|
| `ID` | Subject identifier | Yes |
| `TIME` | Time | Yes |
| `DV` | Observation | Yes |
| `EVID` | 0 = observation, 1 = dose, 2 = other | No |
| `MDV` | Missing-DV flag (0 = present, 1 = missing) | No |
| `AMT` | Dose amount | No |
| `RATE` | Infusion rate | No |
| `CMT` | Compartment number | No |
| any other | Covariates (e.g. `WT`, `AGE`) | No |

All columns (standard and covariates) are available as writable `double` variables inside `$DATA`, `$IMODEL`, `$PREDICT` and `table()`.

### Preprocessing code inside `$DATA`

C code placed after the `$DATA("…")` line is executed **once per data record** before any analysis. Modifications are written back in-place:

```c
$DATA("data.csv")
    if (DVTY == 2.)
        EVID = 2.;          // turns selected records into “other” events
```

If a referenced column does not exist in the header a compile-time error occurs.

---

## Step 3: `$SUBR` becomes `$ADVAN`

```
$SUBR    ADVAN11 TRANS4
```
becomes

```c
$ADVAN(threecomp)
```

### Supported advancer methods

| Method | Description | Notes |
|---|---|---|
| `pred` | Prediction only (no compartmental state) | |
| `onecomp` | One-compartment analytical solution | |
| `onecomp_depot` | One-compartment + depot | Infusions **not** supported |
| `twocomp` | Two-compartment mammillary analytical | |
| `threecomp` | Three-compartment mammillary analytical | Matches ADVAN11 / TRANS4 parameterisation |
| `eigen` | General linear eigensystem (any topology) | Requires `SYSMAT(…)` in `$IMODEL` |
| `eigen_twocomp` | Specialised two-compartment eigensystem | |
| `eigen_threecomp` | Specialised three-compartment eigensystem | |
| `eigen_onecomp_depot` | One-compartment + depot eigensystem | |
| `eigen_twocomp_depot` | Two-compartment + depot eigensystem | |
| `diffeqn_libgsl` | Numerical ODE via GSL | Requires `$DIFFEQN` and `.nstate` |

There is **no `TRANS` keyword**. The analytical advancers look up the expected parameter names (`V1, V2, V3, CL, Q2, Q3` for `threecomp`, etc.) by name; order does not matter.

### Options (C designated initialiser)

```c
$ADVAN(threecomp)
    .firstonly = true,          // call $IMODEL only on first record of each individual
    .predictall = false,        // compute predictions for all records (default false)
```

For ODE / eigen methods additional options exist:

```c
$ADVAN(diffeqn_libgsl)
    .nstate = 3,                // required
    .args.diffeqn.abstol = 1e-9,
    .args.diffeqn.reltol = 1e-9,
    .args.diffeqn.hstart = 0.1,
    .args.diffeqn.steptype = "rkf45",
```

The `eigen*` family is equivalent to NONMEM ADVAN5 (exact analytical solution via eigendecomposition). The system matrix is supplied with the `SYSMAT(…)` macro (row-major order). Example for a classic three-compartment mammillary model:

```c
double k10 = CL / V1;
double k12 = Q2 / V1;
double k21 = Q2 / V2;
double k13 = Q3 / V1;
double k31 = Q3 / V3;
SYSMAT(-k10-k12-k13,  k21,  k31,
        k12,         -k21,   0.,
        k13,           0., -k31);
```

---

## Step 4: `$PK` becomes `$IMODEL`

This block does the same job as `$PK`: it computes each individual’s parameters from thetas, etas and covariates.  
The one structural difference is that you list the model parameters in the block header; the list allows the advancer to find the variables.

```c
$IMODEL(V1, V2, V3, CL, Q2, Q3)
    const double SIZE = WT/70.;
    V1 = THETA(1) * SIZE * exp(ETA(1));
    V2 = THETA(2) * SIZE * exp(ETA(2));
    V3 = THETA(3) * SIZE * exp(ETA(3));
    CL = THETA(4) * pow(SIZE, 0.75) * exp(ETA(4));
    Q2 = THETA(5) * pow(SIZE, 0.75) * exp(ETA(5));
    Q3 = THETA(6) * pow(SIZE, 0.75) * exp(ETA(6));
```

### Structural points

- The parameter list in the header becomes fields of the generated `IMODEL` struct; they must be valid C identifiers and must **not** be reserved (`THETA`, `ETA`, `A`, …).
- The code in `$IMODEL` is executed for every record (or only the first record if `.firstonly = true` in `$ADVAN`).
- All `$IMODEL` parameters are visible later in `$PREDICT` and in `table()`.

### Available symbols (read-only)

| Symbol | Meaning |
|---|---|
| `THETA(i)`, `ETA(i)`, `A(i)` | 1-based (NONMEM-compatible macros) |
| All CSV column names | e.g. `WT`, `AGE` |
| Previously declared `$IMODEL` parameters | |

### Special macros

| Macro | Purpose |
|---|---|
| `ALAG(cmt, t)` | Absorption lag for doses into compartment `cmt` |
| `BIOAVAIL(cmt, f)` | Bioavailability fraction for compartment `cmt` |
| `A_0(cmt, v)` | Initialise amount in compartment at time of first record |
| `SYSMAT(…)` | System matrix for `eigen` advancers (row-major) |
| `INITTIME(t)` | Override model start time |

### C-language issues

- Every statement ends with `;`.
- `exp()`, `pow()`, `log()`, … are case-sensitive.
- `**` and `^` are **not** power operators → use `pow(x, y)`.
- Integer division: `3/4 == 0`. Always write `70.` or `0.75`.
- Local variables must be declared (`const double SIZE = …`).
- Do **not** re-declare the parameters that appear in the `$IMODEL(…)` header.

---

## Step 5: `$ERROR` becomes `$PREDICT`

```c
$PREDICT(IPRED)
    IPRED = A(1)/V1;
    Y = IPRED * (1 + ERR(1));
```

- `$PREDICT` replaces `$ERROR`.
- Variables listed in the header become fields of `PREDICTVARS` and appear as columns in the `.yhat` file.
- `Y` is **always** available and must be assigned the predicted observation (or `NAN` to skip a record). You never list `Y` in the header.
- `ERR(i)` / `EPS(i)` are the residual-error terms (they are zero during pure prediction). They can be non-zero after `simulate();`.
- The classic NONMEM symbols `F`, `S1`…`S*` do **not** exist; all scaling must be written explicitly.
- Multiple DVIDs are handled with ordinary `if` statements:

```c
$PREDICT(IPRED, BPRED)
    IPRED = A(2)/V;
    BPRED = A(3);
    if (DVID == 1)
        Y = IPRED * (1 + ERR(1)) + ERR(2);
    if (DVID == 2)
        Y = BPRED + ERR(3);
```

---

## Step 6: `$THETA`

Two equivalent syntaxes are accepted.

The **C-struct form** is recommended for clarity.

```c
$THETA
    {   2,    5,    15,  ESTIMATE },
    {   5,   20,    50,  ESTIMATE },
    {  20,  100,  1000,  ESTIMATE },
    { 0.1,    1,     5,  ESTIMATE },
    { 0.1,    1,     5,  ESTIMATE },
    { 0.1,  0.5,     5,  ESTIMATE },
```

**NONMEM-style form**

```c
$THETA
    (2, 5, 15)
    (0.1 FIXED)          // or FIX
```

- Each line describes one theta, matching `THETA(1)` … in `$IMODEL`.
- Parameters marked `FIXED` / `FIX` (or given with identical lower = upper = initial) are held constant and never optimised.
- You can mix the two styles inside the same block if desired.

---

## Step 7: `$OMEGA` and `$SIGMA`

### Diagonal omega

```c
$OMEGA(0.1, 0.1, 0.1, 0.1, 0.1, 0.1)
```

Parentheses **are required** for `$OMEGA`; the bare NONMEM form `$OMEGA 0.1 0.1 …` fails to compile.

### Full block omega (lower-triangular)

```c
$OMEGABLOCK(
    0.1,
    0.01, 0.1,
    0.01, 0.01, 0.1)
```

For a block of dimension *N* you must supply *N*(N+1)/2 values, listed row-by-row.

### Same-block (useful for inter-occasion variability)

```c
$OMEGASAME(3)          // duplicates a previously defined 3×3 block
```

### Sigma

```c
$SIGMA(0.1)            // parentheses optional
$SIGMA 0.1, 0.05
```

### Common rule for `$OMEGA` and `$SIGMA`

- A diagonal value of **0 or negative** is treated as FIXED (never estimated).
- Multiple `$OMEGA*` blocks may appear; they define successive blocks of the overall omega matrix.
- All values are **variances** (exactly as in NONMEM).

---

## Step 8: `$EST` becomes `$MAIN`

```
$EST NSIG=3 PRINT=1 MAX=9999 NOABORT POSTHOC METHOD=COND INTER
```
becomes

```c
$MAIN
    estimate();
```

`$MAIN` contains arbitrary C that is executed after the model has been constructed.
A global object `openpmx` of type `OPENPMX` is already initialised.

### Core analysis functions

| Call | Purpose | Typical NONMEM counterpart |
|---|---|---|
| `estimate(…)` | FOCEI population estimation | `$EST METHOD=COND INTER` |
| `evaluate(…)` | Evaluate OFV + ETAs only (no outer optimisation) | |
| `covariance(…)` | Sandwich / R / S matrix + confidence limits | `$COV` |
| `simulate(…)` | Monte-Carlo simulation of ETAs + residuals | `$SIM` |
| `predict()` / `predict_pred()` | Individual / population predictions | |
| `table("cols", …)` | Write custom tables | `$TABLE` |
| `vpc(…)` / `vpc_clean()` | Prediction-corrected VPC | |
| `profile(…)` / `profile_add()` / `profile_clean()` | Likelihood profiles | |
| `reload(…)` | Warm-start from a previous `.ext` file | |
| `npde()` | Normalised prediction distribution errors | |

### Important `estimate()` options (defaults shown)

```c
estimate(
    .nsig          = 3.0,      // significant digits required for convergence
    .maxeval       = 10000,    // maximum outer function evaluations
    .dobjfn        = 1e-3,     // OFV change that signals “stalled”
    .step_initial  = 0.2,      // initial BOBYQA trust-region radius
    .step_refine   = 0.05,     // refined trust-region radius
    .details       = false,    // print per-improvement information
    .verbose       = false     // print every evaluation
);
```

Most classic `$EST` options map directly:

| NONMEM | OpenPMX default / option |
|---|---|
| `METHOD=COND INTER` | FOCEI (the only method implemented) |
| `NSIG=3` | `.nsig = 3` |
| `MAXEVAL=9999` | `.maxeval` (default 10 000) |
| `POSTHOC` | Individual ETAs are always written to the `.phi` file |
| `PRINT`, `NOABORT` | omit (progress is always shown) |

### Example with explicit settings, table and covariance

```c
$MAIN
    estimate(.nsig=3, .maxeval=9999);
    covariance();                       // after estimate
    table("ID,TIME,DV,IPRED,CWRES", .filename="mytable.csv");
```

### Parallelism

```c
openpmx.nthread = 0;     // default = number of CPU cores minus 1
openpmx.nthread = -1;    // leave one core free
```

### Additional post-estimation tools

```c
// Robust sandwich estimator 
covariance();

// Likelihood-profile confidence limits (two-sided example)
profile(.param.type=PARAM_THETA, .param.index=2,
        .param.lower=0.5, .param.upper=2.0);

// Prediction-corrected VPC
vpc();
vpc_clean();               // erase previous VPC data

// Normalised prediction distribution errors
npde();
```

Results from `vpc()` and `profile()` accumulate across runs; the corresponding `*_clean()` functions erase them.

---

## Step 9: Run it

```sh
./openpmx schnider.gr                 # or: openpmx schnider.gr data.csv
```

Pipeline performed by the `openpmx` script:

1. `openpmxtran` reads the control file and data, generates C source.
2. The C program is compiled and linked against `libopenpmx.a`.
3. Everything inside `$MAIN` is executed.

If the program fails immediately, the most common cause is a missing final newline in the control file.

### Standard output files

| File | Content |
|---|---|
| `*.out` | Run log, final estimates, messages |
| `*.ext` | Parameter history (one line per improvement) |
| `*.phi` | Individual ETAs and objective-function contributions |
| `*.yhat` | Predictions, residuals, compartment amounts |
| `*.cov` / `*.cov.ext` | Covariance-step results (when requested) |
| `*.profile.iter` | Likelihood-profile points |
| `*.table.NNN.txt` | Tables written by `table()` without an explicit name |

---

## Step 10: Post-run graphics

The supplied `graphics.R` script reads the standard tables and produces a conventional set of diagnostic plots.

A configuration side-file can be written with the `$FILE` block:

```c
$FILE("graphics")
NAME    VALUE  TYPE     SETTING
DVID    1      name     Concentration
DVID    1      scale    log
DVID    2      name     Effect
```

This produces `<controlfile>.graphics`, which `graphics.R` can pick up automatically.

---

## Quick checklist for a clean conversion

1. CSV header contains only valid C identifiers and ends with a newline.
2. `$ADVAN` method matches the intended structure (or use `eigen` / `diffeqn_libgsl` for non-standard topologies).
3. All statements inside `$IMODEL` / `$PREDICT` end with `;` and use C math functions (`exp`, `pow`, …).
4. `$OMEGA` is always written with parentheses.
5. The control file itself ends with a newline.
6. After the first successful run, inspect `.out`, `.ext`, `.phi` and `.yhat` before adding covariance / VPC / profile steps.
