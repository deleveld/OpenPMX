# Likelihood profiles

After a model has been estimated, we can look at the covariance step to
provide an estimate of the certainty associated with a parameter values.
However, the are just an approximation as they assume a smooth, symmetric,
parabolic shape of the likelihood surface. To get a better view of the likelihood
surface around a paramater you can generate the likelihood profiles.

Likeliood profiles do not assume that the uncertainty bounds are symmetric or parabolic
and the allow a degree of deviation from smoothness as well.

You request the profile step with a call to `profile();` in the `$MAIN` section.
You must specify the parameter that you are interested in. You can only
generate profiles for THETA, SIGMA, and OMEGA values along the diagonal.

## Model from covariate analysis (age on V2, OMEGA(5) fixed 0)

We will consider the model from the covariate analysis and covariance step
which has age covariate on V2 and OMEGA(5,5) being fixed to 0. For this
first example, we will determine the upper and lower limits for V1 for
a change in objective function of 6.64. 

```console
$DATA(data.csv)
$ADVAN(threecomp) 
$IMODEL(V1, V2, V3, CL, Q2, Q3)
	const double SIZE = WT/70.;
	V1 = THETA(1) * SIZE * exp(ETA(1));
	V2 = THETA(2) * SIZE * exp(ETA(2) + THETA(7)*(AGE-35.)); 
	V3 = THETA(3) * SIZE * exp(ETA(3));
	CL = THETA(4) * pow(SIZE, 0.75) * exp(ETA(4));
	const double sizeV2 = V2/THETA(2);
	Q2 = THETA(5) * pow(sizeV2, 0.75) * exp(ETA(5));
	const double sizeV3 = V3/THETA(3);
	Q3 = THETA(6) * pow(sizeV3, 0.75) * exp(ETA(6));
$PREDICT(IPRED)
	IPRED = A(1)/V1;
	Y = IPRED * (1. + ERR(1));
$THETA
	{   1,   2,   10,  ESTIMATE     },
	{   5,   20,   50,  ESTIMATE     },
	{   20,   100,   1000,  ESTIMATE     },
	{   0.1,   2,   5,  ESTIMATE     },
	{   0.1,   2,   5,  ESTIMATE     },
	{   0.1,   1,   5,  ESTIMATE     },
	{   -0.1,   0,   0.1,  ESTIMATE     },
$OMEGA(0.1, 0.1, 0.1, 0.1, 0, 0.1)
$SIGMA(0.1)
$MAIN
	estimate();
	covariance();

	profile_clean();
	profile(.param = {
				.type = PARAM_THETA,
				.index = 1
			});
```

OpenPMX then fixed V1 at various limits and tries to find the V1 value for
which the objective function is some amount higher than the fully estimated
model.

Run the model and get the estimation results, which are the same as we
found previously in the covariance step.

```console
time 0.990 neval 512 objfn -3101.257768 nsig 3.3 nparam 13
```

On generation, profiles are only added to the `.profile.iter` file. To
clear previous runs, call `profile_clear();` before `profile();`

All of the the samples along the profile are in the `.profile.iter` file.
The estimates of the upper and lower limits are noted in the table having
OBJFN and NEVAL values of 0.

```console
         TYPE        INDEX                    VALUE                    OBJFN                   TARGET        NEVAL
        theta            1       5.4786617343559998      -3101.2577683160475      -3094.6228717150261            0
        theta            1       3.2393308671779999      -3065.9625206589076      -3094.6228717150261            1
        theta            1       4.5077556352072277      -3092.8052592929525      -3094.6228717150261            2
        theta            1       4.6184576756613742      -3094.6669924111957      -3094.6228717150261            3
        theta            1       4.6156698836153351                        0      -3094.6228717150261            0
        theta            1       5.4786617343559998      -3101.2577683160475      -3094.6228717150261            0
        theta            1       7.7393308671779995       -3081.870540793765      -3094.6228717150261            1
        theta            1       6.8011634086758166      -3092.1079378121631      -3094.6228717150261            2
        theta            1       6.6048390769700127      -3094.1732807312269      -3094.6228717150261            3
        theta            1       6.5604511778703403                        0      -3094.6228717150261            0
```

These can be better visualized with the `graphics.R` script which also
shows the parabolic limits from the covariance step. Here it is clear that
the covariance limits are different than the profile limits.

![Likelihood profile](age_v2_remove_etaq2.gr.profile_v1.png)

It is possible to interpolate the profile for a number of points to get
a more accurate impression of the curvature. You can set the `.nextra`
value for the profile configuration.

```console
	profile(.param = {
				.type = PARAM_THETA,
				.index = 1
			},
			.nextra = 10);
```

The resulting profile shows the sample points uniformly distributed
between the upper and lower limits.

![Likelihood profile](age_v2_remove_etaq2_nextra.gr.profile_v1.png)

