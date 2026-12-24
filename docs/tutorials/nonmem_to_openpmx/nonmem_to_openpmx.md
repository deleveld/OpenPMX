# Converting a NONMEM control file to OpenPMX 

OpenPMX control files keep the NONMEM block layout, but the code inside the blocks is **C language**, not Fortran-like.  
The overall structure of your model carries over almost one-to-one; most of the work is small syntax changes.

---

## Overview mapping

| NONMEM | OpenPMX | Notes / extra options |
|---|---|---|
| `$PROB` | free text before the first `$` | Preamble text is ignored |
| `$INPUT` | not needed | Variable names come from the CSV header; must be valid C identifiers |
| `$DATA` | `$DATA("file.csv")` | Optional if the file is the 2nd argument to `openpmx` (not both). Supports per-record C preprocessing |
| `$SUBR ADVAN*` | `$ADVAN(method)` | Many more methods available (see Step 3) |
| `$PK` | `$IMODEL(param, …)` | Parameters listed in the header become struct fields |
| `$ERROR` | `$PREDICT(var, …)` | `Y` always available; extra vars appear in `.yhat` |
| `$THETA` | `$THETA` | Two syntaxes accepted (C-struct or NONMEM-style) |
| `$OMEGA` / `$OMEGABLOCK` | `$OMEGA` / `$OMEGABLOCK` / `$OMEGASAME` | Multiple blocks allowed; 0 or negative = FIXED |
| `$SIGMA` | `$SIGMA` | Parentheses optional |
| `$EST` / `$COV` / `$TABLE` … | `$MAIN` with function calls | `estimate()`, `covariance()`, `table()`, `simulate()`, etc. |
| `$DES` | `$DIFFEQN` | Required only for ODE advancers |

**General rules**

- The control file **must end with a newline**.
- `$ADVAN`, `$IMODEL` and `$MAIN` are **required**.
- A block starts with `$` in the first column. Unknown blocks (including `$PROB`, `$INPUT`, `$PK`, `$ERROR`, `$SUBR`, `$EST`) are errors.
- `$DATA`, `$ADVAN`, `$IMODEL`, `$PREDICT`, `$DIFFEQN`, `$THETA` and `$MAIN` may each appear only once.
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
- Anything before the first line starting with `$` is a preamble and is ignored.
- No comment markers are required, but comment stripping still applies: an unterminated `/*` is an error.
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
- Header names **must be valid C identifiers** (letters, digits, underscore) that do not start with a digit or underscore and are not C keywords.
- Columns, `$IMODEL` parameters and `$PREDICT` variables share one namespace: names must be unique, and must clash with a reserved name within OpenPMX or the C language.
- The data file is comma-separated if the header contains a comma, otherwise whitespace-separated.
- Values must be finite numbers, `.` or `NA`; the last two become `NAN`.
- Every row must have as many values as the header. Blank lines are skipped.
- `IGNORE=@` (or any other IGNORE) is not needed
- Alternatively the `$DATA` block can be omitted entirely and the filename passed as the second argument to the `openpmx` script:

  ```sh
  ./openpmx model.gr data.csv
  ```

  Giving a filename in both places is an error. To keep preprocessing code while passing the file on the command line, use `$DATA()`.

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

All columns are writable `double` variables inside `$DATA`, and read-only in `$IMODEL`, `$PREDICT` and `$DIFFEQN`. They can also be listed in `table()`.

### Preprocessing code inside `$DATA`

C code placed after the `$DATA("…")` line is executed **once per data record** before any analysis. Modifications are written back in-place:

```c
$DATA("data.csv")
    if (DVTY == 2.)
        EVID = 2.;          // turns selected records into “other” events
```

If a referenced column does not exist in the header a compile-time error occurs.

This can also be used for a transform-both-sides approach, here log-transforming the observations:

```c
$DATA("data.csv")
    if (EVID == 0) DV = log(DV);
```

The prediction in `$PREDICT` must be transformed the same way, e.g. `Y = log(IPRED) + ERR(1);`. Observations must be positive, and objective function values are not directly comparable with those from a fit on the untransformed scale.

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

### Advancer options

Advancer options are given as C designated initialisers.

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

### Available symbols

| Symbol | Meaning |
|---|---|
| `THETA(i)`, `ETA(i)`, `A(i)`, `SIGMA(i)` | 1-based, read-only |
| All CSV column names | e.g. `WT`, `AGE` (read-only) |
| `$IMODEL(…)` parameters | Assignable; each starts with its previously stored value |

### Special macros

| Macro | Purpose |
|---|---|
| `ALAG(cmt, t)` | Absorption lag for doses into compartment `cmt` |
| `BIOAVAIL(cmt, f)` | Bioavailability fraction for compartment `cmt` |
| `A_0(cmt, v)` | Initialise amount in compartment at time of first record |
| `SYSMAT(…)` | System matrix for `eigen` advancers (row-major) |
| `INITTIME(t)` | Override model start time |
| `T` | Time of the current state (read-only), only differs from `TIME` from dataset when `INITTIME()` is used |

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
- `$PREDICT` is optional for translation, but without it `Y` is always `NAN`.
- Variables listed in the header become fields of `PREDICTVARS` and appear as columns in the `.yhat` file. They start as `NAN`.
- `Y` is **always** available and must be assigned the predicted observation (or `NAN` to skip a record). You never list `Y` in the header.
- `loglik` is also available (initially 0) and is returned with `Y`.
- `THETA(i)`, `ETA(i)`, `A(i)`, `SIGMA(i)`, the data columns and the `$IMODEL` parameters can be read.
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

### `$DES` becomes `$DIFFEQN`

Assign derivatives with `DADT(i)`. `A(i)`, `T` (integration time, as in NONMEM `$DES`), `THETA(i)`, `ETA(i)`, `SIGMA(i)`, the data columns and the `$IMODEL` parameters can be read.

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
- NONMEM-style groups must be `(lower, init, upper)`, optionally with `FIXED`, or `(value FIXED)`. Bare values, `(init)` and `(lower, init)` are errors, as are commas between groups.
- Parameters marked `FIXED` / `FIX` (or given with identical lower = upper = initial) are held constant and never optimised.
- **Do not mix the two styles.** A `{` anywhere in the block makes the whole block C code.

---

## Step 7: `$OMEGA` and `$SIGMA`

All values are **variances** (exactly as in NONMEM).

A diagonal value of **0 or negative** is treated as FIXED (never estimated).

Multiple `$OMEGA*` blocks may appear; they define successive blocks of the overall omega matrix.

### Diagonal omega

```c
$OMEGA(0.1, 0.1, 0.1, 0.1, 0.1, 0.1)
```

Inside the parentheses, separate values with commas or whitespace.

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
$OMEGASAME(3)          // one positive integer: size of the block being repeated
```

### Sigma

```c
$SIGMA(0.1)            // parentheses optional
$SIGMA 0.1, 0.05
```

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
| `evaluate(…)` | Evaluate OFV + ETAs only (no outer optimisation) | $EST MAXEVAL=0 |
| `covariance(…)` | Sandwich / R / S matrix + confidence limits | `$COV` |
| `simulate(…)` | Monte-Carlo simulation of ETAs + residuals | `$SIM` |
| `predict()` / `predict_pred()` | Individual / population predictions | |
| `table("cols", …)` | Write custom tables | `$TABLE` |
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

### Additional post-estimation tools

```c

// Normalised prediction distribution errors
npde();
```

---

## Step 9: Run it

```sh
./openpmx schnider.gr                 # with $DATA("file.csv")
./openpmx schnider.gr data.csv        # without a filename in $DATA
```

Pipeline performed by the `openpmx` script:

1. `openpmxtran` reads the control file and data, writes `<controlfile>.c`.
2. The C program is compiled and linked against `libopenpmx.a`.
3. Everything inside `$MAIN` is executed.

Any compilation errors or warnings are printed. The generated C code remains available as `<controlfile>.c` and can be inspected to
understand the source of the errors aor warnings.

### Standard output files

| File | Content |
|---|---|
| `<controlfile>.out` | Estimate run log, final estimates, messages |
| `<controlfile>.ext` | Parameter history (one line per improvement) |
| `<controlfile>.phi` | Individual ETAs and objective-function contributions |
| `<controlfile>.yhat` | Predictions, residuals, compartment amounts |
| `<controlfile>.cov` / `*.cov.ext` | Covariance-step results (when requested) |
| `<controlfile>.table.NNN.txt` | Tables written by `table()` without an explicit name |

---

## Advanced features

These have no direct parallel in a NONMEM control file.

### `$FUNCTIONS`: C helper functions

The code is placed just before `main()`, after the model code, so its functions can be called from `$MAIN` but not from `$IMODEL`, `$PREDICT`, `$DIFFEQN` or `$DATA`. At most 10 blocks.

### `$FILE`: side-files

`$FILE("name")` writes the block content to `<controlfile>.name` during translation. The name must be a plain filename (no directories). Comments are stripped from the content too, so `//` and `/* … */` will not survive. At most 10 blocks.

### Post-run graphics with `graphics.R`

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

### TCI macros (`$IMODEL`)

| Macro | Purpose |
|---|---|
| `TCIINIT(…)` | Configure TCI |
| `TCITARGET(v)` | Set the TCI target |
| `TCISTARTED()` | Whether TCI has started |

### VPC and likelihood profiles (`$MAIN`)

```c
// Prediction-corrected VPC
vpc();

// Likelihood-profile confidence limits (two-sided example)
profile(.param.type=PARAM_THETA, .param.index=2,
        .param.lower=0.5, .param.upper=2.0);
```

Results from both accumulate across runs; `profile_clean()` erases profile results, and `profile_add()` is also available. Profile points are written to `<controlfile>.profile.iter`.

### Parallelism (`$MAIN`)

```c
openpmx.nthread = 0;     // default = number of CPU cores minus 1
openpmx.nthread = -1;    // leave one core free
```

---

## Quick checklist for a clean conversion

1. CSV header contains only valid, unique, non-reserved C identifiers.
2. `$ADVAN` method matches the intended structure (or use `eigen` / `diffeqn_libgsl` for non-standard topologies).
3. All statements inside `$IMODEL` / `$PREDICT` end with `;` and use C math functions (`exp`, `pow`, …).
4. `$OMEGA` is always written with parentheses.
5. The control file itself ends with a newline.
6. After the first successful run, inspect `.out`, `.ext`, `.phi` and `.yhat` before adding covariance or other analysis steps.
