#!/usr/bin/env Rscript
# Diagnostic plotting for a population PK/PD run (NONMEM-style output files).
# Usage: graphics.R [--only=<plot>[,<plot>...]] <controlfile/runname> [datafile]
#   plots: iterations, covariates, yhat, npde, profiles, vpc, individuals

# Design: The control file is required. Every derived file is optional.
# Each is read into a data.frame if it exists (NULL otherwise), and each
# plot section is guarded by is.data.frame() checks, so the script
# produces whatever plots the available files allow.
# All plots go into a single multi-page A4-landscape PDF.

# ==============================================================================
# 1. Input loading & data preparation
# ==============================================================================

read_upper_table <- function(path, label=NULL)
{
	if (is.null(path) || length(path) == 0L || is.na(path) || !file.exists(path))
		return(NULL)
	if (!is.null(label))
		cat(sprintf("read %s \"%s\"\n", label, path))
	df <- read.table(path, header=TRUE, stringsAsFactors=FALSE)
	names(df) <- toupper(names(df))
	df
}

resolve_datafile <- function(controlfile, datafile)
{
	if (!is.null(datafile) && length(datafile) > 0L && !is.na(datafile) && file.exists(datafile))
		return(datafile)
	if (is.null(controlfile) || length(controlfile) == 0L || is.na(controlfile) || !file.exists(controlfile))
		return(NULL)

	# slurp the control file into one string so the regex can span lines
	file_lines <- readLines(controlfile, warn=FALSE)
	file_content <- paste(file_lines, collapse="\n")
	# look for a $DATA(<name>) record and capture what is inside the parentheses
	data_match <- regmatches(file_content, regexec("\\$DATA\\(([^)]+)\\)", file_content))
	if (length(data_match[[1]]) < 2L)
		return(NULL)
	extracted <- data_match[[1]][2]   # [1] is the full match, [2] the captured filename
	if (!is.na(extracted)) {
		extracted <- gsub("['\"]", "", extracted)  # strip quotes around the filename
		extracted <- trimws(extracted)
	}
	extracted
}

read_dataset <- function(datafile)
{
	if (is.null(datafile) || length(datafile) == 0L || is.na(datafile) || !file.exists(datafile))
		return(NULL)
	cat(sprintf("read data \"%s\"\n", datafile))
	data <- read.table(datafile, header=TRUE, stringsAsFactors=FALSE)
	# format sniffing: if whitespace splitting gave one column, the file is comma separated
	if (length(names(data)) == 1)
		data <- read.csv(datafile, header=TRUE, stringsAsFactors=FALSE)
	# upper-case all column names so later lookups (ID, TIME, DV...) are case-insensitive
	names(data) <- toupper(names(data))
	data
}

derive_covariates <- function(covfile, data)
{
	# Covariates: reduced to ONE row per individual so rows align with phi
	if (file.exists(covfile)) {
		cov <- read_upper_table(covfile, "covariates")
		# keep the first row of each run of identical IDs (assumes data sorted by ID)
		newid <- c(TRUE, diff(cov[["ID"]]) != 0)
		return(cov[newid, , drop=FALSE])
	}

	if (!is_df(data))
		return(NULL)

	cat("make covariates from data\n")
	cov <- data
	names(cov) <- toupper(names(cov))

	# covariates are constant for each individual (drops TIME, DV, AMT, etc.)
	# and have more than one distinct value across the dataset
	id_groups <- split(seq_len(nrow(cov)), cov[["ID"]])
	keep <- vapply(names(cov), function(j) {
		col <- cov[[j]]
		if (length(unique(col)) <= 1)
			return(FALSE)
		all(vapply(id_groups, function(idx) length(unique(col[idx])) == 1L, logical(1)))
	}, logical(1))

	cov <- cov[, keep, drop=FALSE]
	newid <- c(TRUE, diff(cov[["ID"]]) != 0)
	cov[newid, , drop=FALSE]
}

attach_run_columns <- function(df, data, yhat=NULL)
{
	if (!is_df(df))
		return(NULL)

	if (is_df(data)) {
		df[["ID"]] <- data[["ID"]]
		df[["TIME"]] <- data[["TIME"]]
		dnames <- names(data)
		if ("DVTY" %in% dnames)
			df[["DVTY"]] <- data[["DVTY"]]
		else if ("DVID" %in% dnames)
			df[["DVID"]] <- data[["DVID"]]
	}
	if (is_df(yhat) && "YHAT" %in% names(yhat))
		df[["YHAT"]] <- yhat[["YHAT"]]
	df
}

load_run_inputs <- function(filename, datafile=NULL)
{
	configfile    <- paste0(filename, ".graphics")       # plot settings (names, scales, covariate types)
	extfile       <- paste0(filename, ".ext")            # parameter estimates per iteration
	phifile       <- paste0(filename, ".phi")            # individual (empirical Bayes) ETAs
	covfile       <- paste0(filename, ".covariates")     # covariates per record
	yhatfile      <- paste0(filename, ".yhat")           # individual predictions
	npdefile      <- paste0(filename, ".npde")           # npde
	profilefile   <- paste0(filename, ".profile.iter")   # likelihood profile iterations
	covlimitfile  <- paste0(filename, ".cov.limits")     # covariance-step confidence limits
	vpcoutfile    <- paste0(filename, ".vpc.out")        # VPC percentile summaries
	vpcpointsfile <- paste0(filename, ".vpc.points")     # VPC individual points

	# Optional config: table with columns NAME, VALUE, TYPE, SETTING
	# Empty setting fields are read as NA.
	config <- NULL
	if (file.exists(configfile)) {
		cat(sprintf("read config \"%s\"\n", configfile))
		config <- read.table(configfile, header=TRUE, na.strings="")
	}

	resolved_datafile <- resolve_datafile(filename, datafile)
	data <- read_dataset(resolved_datafile)
	ext  <- read_upper_table(extfile, "ext")
	phi  <- read_upper_table(phifile, "phi")
	cov  <- derive_covariates(covfile, data)

	yhat <- read_upper_table(yhatfile, "yhat")
	yhat <- attach_run_columns(yhat, data)

	npde <- read_upper_table(npdefile, "npde")
	npde <- attach_run_columns(npde, data, yhat=yhat)

	profiles  <- read_upper_table(profilefile, "profile")
	covlimits <- read_upper_table(covlimitfile, "cov limits")
	vpcout    <- read_upper_table(vpcoutfile, "vpc out")
	vpcpoints <- read_upper_table(vpcpointsfile, "vpc points")

	list(
		config   =config,
		data     =data,
		ext      =ext,
		phi      =phi,
		cov      =cov,
		yhat     =yhat,
		npde     =npde,
		profiles =profiles,
		covlimits=covlimits,
		vpcout   =vpcout,
		vpcpoints=vpcpoints
	)
}

print_input_summary <- function(inputs)
{
	chk <- function(label, x, need=NULL) {
		if (!is_df(x)) {
			cat(sprintf("%-11s MISSING\n", label))
			return(invisible())
		}
		miss <- setdiff(need, names(x))
		cat(sprintf("%-11s %d rows, %d cols%s\n", label, NROW(x), NCOL(x),
			if (length(miss)) paste0("  -- missing: ", paste(miss, collapse=",")) else ""))
	}

	chk("data",       inputs$data,      c("ID", "TIME"))
	chk("ext",        inputs$ext,       "ITERATION")
	chk("phi",        inputs$phi,       "ID")
	chk("covariates", inputs$cov,       "ID")
	chk("yhat",       inputs$yhat,      c("ID", "TIME", "YHATDV", "YHAT", "YHATVAR"))
	chk("npde",       inputs$npde,      c("NPDE"))
	chk("profiles",   inputs$profiles,  c("TYPE", "INDEX", "VALUE", "OBJFN", "NEVAL", "TARGET"))
	chk("vpc.out",    inputs$vpcout,    c("NAME", "BINMIN", "BINMAX"))
}

# ==============================================================================
# 2. Configuration, scale, & shared plotting helpers
# ==============================================================================

# Unified safe data-frame helpers
is_df <- function(x) is.data.frame(x) && NROW(x) > 0

need_cols <- function(df, cols) {
	is_df(df) && all(cols %in% names(df))
}

# Draw a diagnostic scatter panel with an optional reference line.
# reference: "identity" draws y=x; "zero" draws y=0; "none" draws no line.
plot_scatter_panel <- function(x, y, xlab, ylab, xlim=NULL, ylim=NULL,
                               log="", reference="none", col="grey")
{
	plot(x=x, y=y, type="n", xlab=xlab, ylab=ylab,
	     xlim=xlim, ylim=ylim, log=log)
	points(x=x, y=y, col=col)
	if (reference == "identity")
		abline(0, 1)
	else if (reference == "zero")
		abline(h=0)
	grid()
}

# Look up a user setting in the config table by (NAME, VALUE, TYPE).
# Returns SETTING if exactly one row matches, else the default.
get_config_setting <- function(config, name_val, sub_val, sub_type, default)
{
	if (!is_df(config))
		return(default)

	# which() drops NA comparisons (rows with empty NAME/VALUE/TYPE)
	d <- config[which(config[["NAME"]] == name_val &
	                  config[["VALUE"]] == sub_val &
	                  config[["TYPE"]] == sub_type), ]
	if (nrow(d) == 1 && !is.na(d$SETTING))
		return(d$SETTING)
	default
}

# Scale (transformation) shared by all figures.
# `setting` is the SETTING of a config row with TYPE "scale":
#   "identity"      -> data used as is (default, also for unknown values)
#   "log" or "exp"  -> data are on the log scale: itr=exp maps them back to the
#                      natural scale, tr=log maps natural values to the log scale,
#                      and the axes are drawn logarithmic
make_scale <- function(setting)
{
	if (setting %in% c("log", "exp"))
		return(list(tr=log, itr=exp, islog=TRUE, xlog="x", ylog="y", xylog="xy"))
	if (!setting %in% c("identity", ""))
		cat(sprintf("... unknown scale \"%s\", using identity\n", setting))
	list(tr=identity, itr=identity, islog=FALSE, xlog="", ylog="", xylog="")
}

get_scale <- function(config, name_val, sub_val, default="identity")
	make_scale(get_config_setting(config, name_val, sub_val, "scale", default))

resolve_dvty <- function(df)
{
	pnames <- names(df)
	if ("DVTY" %in% pnames)
		return(df[["DVTY"]])
	if ("DVID" %in% pnames)
		return(df[["DVID"]])
	rep(1, nrow(df))
}

# Draw one profile line; if time jumps backwards, start a new line for the new session.
plot_session_lines <- function(x, y, col="red", lty=1)
{
	sess <- cumsum(c(FALSE, diff(x) < 0))
	for (s in unique(sess))
		lines(x=x[sess == s], y=y[sess == s], col=col, lty=lty)
}

# Write an outer page title on the first panel of each multi-panel page and advance counter.
advance_page_panel <- function(n_plots, page_title)
{
	if (n_plots == 0L)
		title(page_title, outer=TRUE, line=-1)
	n_plots <- n_plots + 1L
	if (n_plots >= prod(par("mfrow")))
		n_plots <- 0L
	n_plots
}

# ==============================================================================
# 3. Diagnostic plot sections
# ==============================================================================

# Parameter vs. iteration: one convergence trace per parameter, 6 per page (2x3).
plot_param_iterations <- function(ext)
{
	cat("check parameter vs. iteration\n")
	if (!is_df(ext)) {
		cat("... no ext file\n")
		return(invisible())
	}

	par(mfrow=c(2, 3), cex=1)
	# iteration <= 0 rows are NONMEM special rows (final estimates, SE, etc.), not the trace
	valid <- ext[["ITERATION"]] > 0
	x <- ext[valid, "ITERATION"]

	for (iname in names(ext)) {
		y <- ext[valid, iname]
		# skip the x column itself and parameters fixed at zero (e.g. unused OMEGA elements)
		if (iname != "ITERATION" && !all(y == 0)) {
			panelid <- sprintf("panel param %s iter", iname)
			cat(paste(" : ", panelid, "\n"))

			plot(x=x, y=y, type="n", xlab="ITERATION", ylab=iname)
			lines(x=x, y=y, col="red")
			grid()
		}
	}
}

# Continuous covariate: scatter of ETA vs covariate with a linear fit shown when p < 0.05.
plot_continuous_covariate <- function(x, y, ylim, cname, ename)
{
	plot(x=x, y=y, type="n", ylim=ylim, xlab=cname, ylab=ename)
	points(x=x, y=y, col="grey")
	abline(h=0)   # reference line at eta=0

	l1 <- lm(y ~ x)
	coef <- summary(l1)$coefficients
	pval_slope <- 1
	# guard: with degenerate x the slope row may be missing
	if (NROW(coef) >= 2 && NCOL(coef) >= 4)
		pval_slope <- coef[2, 4]
	if (!is.nan(pval_slope) && pval_slope < 0.05) {
		abline(l1, col="red", lwd=3)
		legend("topright", legend=sprintf("p=%.4g", pval_slope), bty="n")
	}
	grid()
}

# Categorical covariate: one ETA density per group; highlights groups differing one-vs-rest (p < 0.05).
plot_categorical_covariate <- function(x, y, ylim, cname, ename, config)
{
	dall <- density(y)
	# empty frame (col=NA) just to get axes; extra headroom in y leaves room for the legend
	plot(dall,
	     xlim=ylim,
	     ylim=range(c(dall$y, dall$y * 1.5)),
	     main=NA,
	     xlab=ename,
	     col=NA)
	abline(v=0)

	grp_col <- 2   # start at col 2 (red); 1 is black
	legend_text <- NULL
	legend_col <- NULL
	legend_lwd <- NULL

	for (grp in unique(x)) {
		sel <- grp == x
		dgrp <- density(y[sel])

		# one-vs-rest nonparametric test (no normality assumption on ETAs)
		w <- wilcox.test(y[sel], y[!sel], alternative="two.sided")
		lwd <- 1
		if (w$p.value < 0.05) {
			lwd <- 3
			grp_name <- get_config_setting(config, cname, grp, "name", grp)
			legend_text <- c(legend_text, sprintf("%s (p=%.3g)", grp_name, w$p.value))
			legend_col <- c(legend_col, grp_col)
			legend_lwd <- c(legend_lwd, lwd)
		}

		lines(dgrp, col=grp_col, lwd=lwd)
		grp_col <- grp_col + 1
	}
	grid()

	if (!is.null(legend_text)) {
		legend("topright",
		       legend=legend_text,
		       col=legend_col,
		       lwd=legend_lwd,
		       bty="n", cex=1)
	}
}

# Covariate vs. ETA: one panel per ETA for every covariate, plus ETA pairs plot.
plot_cov_vs_eta <- function(cov, phi, config)
{
	cat("check cov vs. eta\n")
	if (!is_df(cov)) {
		cat("... no cov data\n")
		return(invisible())
	}
	if (!is_df(phi)) {
		cat("... no phi file\n")
		return(invisible())
	}

	eta_names <- grep("ETA", names(phi), value=TRUE)
	active_etas <- eta_names[vapply(eta_names, function(e) !all(phi[[e]] == 0), logical(1))]

	# Symmetric range around 0 across ALL active ETAs so panels are visually comparable
	ylim <- 0
	for (ename in active_etas) {
		y <- phi[[ename]]
		ylim <- range(c(y, -y, ylim))
	}

	for (cname in names(cov)) {
		n_plots <- 0L
		par(mfrow=c(2, 3), cex=1)
		page_title <- get_config_setting(config, cname, ".", "name", cname)
		x <- cov[[cname]]

		for (ename in active_etas) {
			panelid <- sprintf("panel cov %s %s", ename, cname)
			cat(paste(" : ", panelid, "\n"))

			y <- phi[[ename]]
			# covariate type: user setting wins; otherwise auto-detect (<= 5 distinct values => categorical)
			cov_type <- get_config_setting(config, cname, ".", "covariate", "missing")
			if (cov_type == "missing" && length(unique(x)) <= 5)
				cov_type <- "categorical"

			if (cov_type == "categorical")
				plot_categorical_covariate(x, y, ylim, cname, ename, config)
			else
				plot_continuous_covariate(x, y, ylim, cname, ename)

			n_plots <- advance_page_panel(n_plots, page_title)
		}
	}

	# eta vs. eta plot
	phi2 <- phi[, eta_names, drop=FALSE]
	if (ncol(phi2) >= 2)
		pairs(phi2)
}

# Goodness of fit: DV vs PRED, DV vs YHAT, CWRES vs YHAT, and DV/PRED/YHAT/CWRES vs TIME per DVTY.
plot_yhat_diagnostics <- function(yhatdata, config)
{
	cat("check yhat\n")
	if (!is_df(yhatdata)) {
		cat("... no yhat data\n")
		return(invisible())
	}
	if (!need_cols(yhatdata, c("YHATDV", "YHAT")))
		return(invisible())

	pnames <- names(yhatdata)

	preddvid <- resolve_dvty(yhatdata)
	dvid_types <- unique(na.omit(preddvid))
	pointcol <- "grey"

	# YHATVAR == 0 marks rows that are not real observations (dose rows etc.)
	timevalid <- yhatdata[["YHATVAR"]] != 0
	timelim <- range(yhatdata[timevalid, "TIME"])

	for (dname in dvid_types) {
		n_plots <- 0L
		par(mfrow=c(2, 3), cex=1)

		sc <- get_scale(config, "DVTY", dname)
		itr <- sc$itr
		logy <- sc$ylog
		logxy <- sc$xylog

		valid <- yhatdata[["YHATVAR"]] != 0 & preddvid == dname
		if (all(!valid, na.rm=TRUE))
			next

		cat(sprintf("plot yhatdata dvid %s\n", dname))
		id <- yhatdata[valid, "ID"]
		dv <- itr(as.numeric(yhatdata[valid, "YHATDV"]))
		yhat <- itr(as.numeric(yhatdata[valid, "YHAT"]))
		lim <- range(c(dv, yhat), na.rm=TRUE)

		# panel 1: DV vs PRED (population prediction), identity line
		panelid <- sprintf("panel DV PRED %s", dname)
		cat(paste(" : ", panelid, "\n"))
		if ("PRED" %in% pnames) {
			ppred <- itr(yhatdata[valid, "PRED"])
			lim <- range(c(lim, ppred))
			plot_scatter_panel(ppred, dv, "PRED", "DV", xlim=lim, ylim=lim,
			                   log=logxy, reference="identity", col=pointcol)
		} else {
			frame()
		}

		# panel 2: DV vs YHAT (individual prediction)
		panelid <- sprintf("panel DV YHAT %s", dname)
		cat(paste(" : ", panelid, "\n"))
		plot_scatter_panel(yhat, dv, "YHAT", "DV", xlim=lim, ylim=lim,
		                   reference="identity", col=pointcol)

		# panel 3: CWRES vs YHAT (individual prediction)
		panelid <- sprintf("panel CWRES YHAT %s", dname)
		cat(paste(" : ", panelid, "\n"))
		if ("CWRES" %in% pnames) {
			cwres <- itr(yhatdata[valid, "CWRES"])
			ylim <- range(c(cwres, -cwres), na.rm=TRUE)
			plot_scatter_panel(yhat, cwres, "YHAT", "CWRES", xlim=lim, ylim=ylim,
			                   reference="zero", col=pointcol)
		} else {
			frame()
		}

		if ("TIME" %in% pnames) {
			time <- yhatdata[valid, "TIME"]

			# panel 4: DV and PRED vs time
			panelid <- sprintf("panel PRED TIME %s", dname)
			cat(paste(" : ", panelid, "\n"))
			if ("PRED" %in% pnames) {
				ppred <- itr(yhatdata[valid, "PRED"])
				plot(x=time, y=dv, type="n", xlab="TIME", ylab="DV, PRED", xlim=timelim, ylim=lim, log=logy)
				points(x=time, y=dv, col=pointcol)
				for (i in unique(id))
					plot_session_lines(time[id == i], ppred[id == i], col="red")
				grid()
			} else {
				frame()
			}

			# panel 5: DV and YHAT vs time
			panelid <- sprintf("panel YHAT TIME %s", dname)
			cat(paste(" : ", panelid, "\n"))
			plot(x=time, y=dv, type="n", xlab="TIME", ylab="DV, YHAT", xlim=timelim, ylim=lim, log=logy)
			points(x=time, y=dv, col=pointcol)
			for (i in unique(id))
				plot_session_lines(time[id == i], yhat[id == i], col="red")
			grid()

			# panel 6: CWRES vs time
			panelid <- sprintf("panel CWRES TIME %s", dname)
			cat(paste(" : ", panelid, "\n"))
			if ("CWRES" %in% pnames) {
				cwres <- itr(yhatdata[valid, "CWRES"])
				ylim <- range(c(cwres, -cwres), na.rm=TRUE)
				plot_scatter_panel(time, cwres, "TIME", "CWRES", xlim=timelim, ylim=ylim,
				                   reference="zero", col=pointcol)
			} else {
				frame()
			}
		}

		page_title <- get_config_setting(config, "DVTY", dname, "name", sprintf("data type %s", dname))
		advance_page_panel(n_plots, page_title)
	}
}

# NPDE diagnostics: density vs N(0,1), normal Q-Q plot, NPDE vs TIME, and NPDE vs YHAT per DVTY.
plot_npde_diagnostics <- function(npdedata, config)
{
	cat("check npde\n")
	if (!is_df(npdedata)) {
		cat("... no npde data\n")
		return(invisible())
	}
	if (!need_cols(npdedata, "NPDE"))
		return(invisible())

	pnames <- names(npdedata)

	preddvid <- resolve_dvty(npdedata)
	dvid_types <- unique(na.omit(preddvid))
	pointcol <- "grey"

	# NPDE == NA marks rows that are not real observations (dose rows etc.)
	timevalid <- !is.na(npdedata[["NPDE"]])
	timelim <- range(npdedata[timevalid, "TIME"], na.rm=TRUE)

	for (dname in dvid_types) {
		n_plots <- 0L
		par(mfrow=c(2, 3), cex=1)

		sc <- get_scale(config, "DVTY", dname)
		itr <- sc$itr

		valid <- !is.na(npdedata[["NPDE"]]) & preddvid == dname
		if (all(!valid, na.rm=TRUE))
			next

		cat(sprintf("plot npde dvid %s\n", dname))
		npde <- as.numeric(npdedata[valid, "NPDE"])
		lim <- range(c(npde, -npde), na.rm=TRUE)

		npde_clean <- npde[is.finite(npde)]
		if (length(npde_clean) < 2)
			next

		# panel 1: NPDE density vs. standard normal N(0, 1)
		npde_mean <- mean(npde_clean)
		npde_sd <- sd(npde_clean)
		d_npde <- density(npde_clean)

		d_xlim <- range(c(d_npde$x, -4, 4), na.rm=TRUE)
		x_grid <- seq(d_xlim[1], d_xlim[2], length.out=200)
		y_norm <- dnorm(x_grid, mean=0, sd=1)
		d_ylim <- c(0, max(c(d_npde$y, y_norm), na.rm=TRUE) * 1.35)
		col <- adjustcolor("blue", 0.25)

		panelid <- sprintf("panel NPDE density %s", dname)
		cat(paste(" : ", panelid, "\n"))

		plot(x=d_npde$x, y=d_npde$y, type="n",
			 xlab="NPDE", ylab="Density", xlim=d_xlim, ylim=d_ylim)
		polygon(c(x_grid[1], x_grid, x_grid[length(x_grid)]),
				c(0, y_norm, 0),
				col=col, border=NA)
		abline(v=0, lty=3, col="grey50")
		lines(x=d_npde$x, y=d_npde$y, col="black", lwd=2)
		grid()
		legend("topright",
			   legend=c(sprintf("NPDE (%.3g, %.3g)", npde_mean, npde_sd), "N(0, 1)"),
			   border=c(NA, NA),
			   col=c("black", col),
			   lty=c(1, 1),
			   lwd=c(2, 8),
			   bty="n", cex=0.95)

		# panel 2: Normal Q-Q plot of NPDE vs. N(0, 1)
		npde_sorted <- sort(npde_clean)
		q_theo <- qnorm(ppoints(length(npde_sorted)))
		qq_lim <- range(c(q_theo, npde_sorted), na.rm=TRUE)

		plot(x=q_theo, y=npde_sorted, type="n",
			 xlab="Theoretical Quantiles N(0, 1)", ylab="Sample Quantiles (NPDE)",
			 xlim=qq_lim, ylim=qq_lim)
		points(x=q_theo, y=npde_sorted, col=pointcol)
		abline(0, 1, col="black")
		grid()

		frame()

		# panel 4: NPDE vs TIME
		panelid <- sprintf("panel NPDE time %s", dname)
		cat(paste(" : ", panelid, "\n"))

		x <- as.numeric(npdedata[valid, "TIME"])
		plot_scatter_panel(x, npde, "TIME", "NPDE", xlim=timelim, ylim=lim,
		                   reference="zero", col=pointcol)

		# panel 5: NPDE vs YHAT
		panelid <- sprintf("panel NPDE YHAT %s", dname)
		cat(paste(" : ", panelid, "\n"))

		if ("YHAT" %in% pnames) {
			x <- itr(npdedata[valid, "YHAT"])
			plot_scatter_panel(x, npde, "YHAT", "NPDE", ylim=lim,
			                   reference="zero", col=pointcol)
		} else {
			frame()
		}

		page_title <- get_config_setting(config, "DVTY", dname, "name", sprintf("data type %s", dname))
		advance_page_panel(n_plots, page_title)
	}
}

# Likelihood profiles: objective function vs parameter value with profile and Wald CIs.
plot_likelihood_profiles <- function(profiles, covlimits)
{
	cat("check likelihood profiles\n")
	if (!is_df(profiles)) {
		cat("... no likelihood profiles\n")
		return(invisible())
	}

	par(mfrow=c(2, 3), cex=1)

	p <- profiles[!duplicated(profiles), ]
	p$profilegroup <- paste0(p[["TYPE"]], p[["INDEX"]])
	groups <- unique(p$profilegroup)
	p <- p[is.finite(p$VALUE), ]

	covlim <- covlimits
	if (is_df(covlim))
		covlim$profilegroup <- paste0(covlim[["TYPE"]], covlim[["INDEX"]])

	for (i in groups) {
		idata <- p[p$profilegroup == i, ]

		# omega fixed at zero (unused row/col): nothing to profile
		fv <- idata[idata[["NEVAL"]] == 0 & idata[["OBJFN"]] != 0, "VALUE"]
		if (length(fv) == 0)
			fv <- idata[["VALUE"]]
		if (all(idata[["TYPE"]] == "omega") && all(fv == 0)) {
			cat(sprintf("skip profile %s (fixed at zero)\n", i))
			next
		}

		# marker rows (OBJFN==0, TARGET!=0) hold exact profile limits from root finder
		bounds <- idata[idata$OBJFN == 0. & idata$TARGET != 0., "VALUE"]
		idata <- idata[idata$OBJFN != 0., ]
		final <- idata[idata$NEVAL == 0, ]   # NEVAL==0: converged estimate

		minobjfn <- min(idata$OBJFN)
		pheight <- max(final$TARGET - minobjfn)

		# covariance-step (Wald-type) limits for comparison, if available
		covlower <- NA
		covupper <- NA
		cheight <- 0
		if (is_df(covlim)) {
			covdata <- covlim[covlim$profilegroup == i, ]
			if (length(covdata$LOWER) == 1 && length(covdata$UPPER) == 1) {
				covlower <- covdata$LOWER
				covupper <- covdata$UPPER
			}
			cheight <- max(covlim$DOBJFN)
		}
		dheight <- max(pheight, cheight)

		idata <- idata[order(idata$VALUE), ]
		type <- unique(idata[["TYPE"]])
		idx <- unique(idata[["INDEX"]])
		plottitle <- paste0(type, "(", idx, ")")

		sc <- make_scale(if (type %in% c("omega", "sigma")) "log" else "identity")
		tr <- sc$tr
		itr <- sc$itr
		xlog <- sc$xlog

		# x range: span the limits plus 20% margin on each side, padded on the transformed scale
		range_lower <- tr(min(bounds, covlower, na.rm=TRUE))
		range_upper <- tr(max(bounds, covupper, na.rm=TRUE))
		span <- range_upper - range_lower
		xlim <- itr(c(range_lower - 0.2 * span, range_upper + 0.2 * span))

		panelid <- sprintf("panel profile %s %s", type, idx)
		cat(paste(" : ", panelid, "\n"))

		x <- idata[["VALUE"]]
		y <- idata[["OBJFN"]]
		plot(x=x, y=y, type="n", xlab=plottitle, ylab="Objective function",
		     xlim=xlim, ylim=c(minobjfn, minobjfn + dheight * 3), log=xlog)

		# shaded box=profile-likelihood confidence interval
		lower <- tr(min(bounds))
		upper <- tr(max(bounds))
		rect(xleft=itr(lower), xright=itr(upper), ybottom=minobjfn - 20, ytop=minobjfn + pheight,
		     col="lightsteelblue", border="lightsteelblue")

		# blue outline=covariance-step interval
		covlegend <- ""
		if (!is.na(covlower) && !is.na(covupper)) {
			rect(xleft=covlower, xright=covupper, ybottom=minobjfn - 20, ytop=minobjfn + cheight,
			     col=NA, border="blue")
			covlegend <- sprintf("cov [%.3g, %.3g]", covlower, covupper)
		}

		# monotone Hermite interpolation fitted on transformed x axis
		sfunc <- splinefun(x=tr(x), y=y, method="monoH.FC", ties=mean)
		xl <- itr(seq(tr(xlim[1]), tr(xlim[2]), length.out=100))
		lines(x=xl, y=sfunc(tr(xl)), col="red")

		if (covlegend != "") {
			covmid <- (tr(covlower) + tr(covupper)) / 2
			covhalf <- (tr(covupper) - tr(covlower)) / 2
			yp <- minobjfn + cheight * ((tr(xl) - covmid) / covhalf)^2
			lines(x=xl, y=yp, col="blue", lty=3, lwd=2)
		}

		points(x=x, y=y, pch=21, col="red", bg="white", cex=0.8)
		value <- final[["VALUE"]]
		points(x=value, y=final[["OBJFN"]], col="black", pch=16)

		legend("top",
		       legend=c(sprintf("estimate %.3g", value),
		                  sprintf("profile [%.3g, %.3g]", itr(lower), itr(upper)),
		                  covlegend),
		       bty="n", cex=1)

		grid()
		box()
	}
}

# VPC plots: one page per VPC name, strata stacked vertically.
plot_vpc <- function(vpcout, vpcpoints, config)
{
	cat("check vpc plots\n")
	if (!is_df(vpcout)) {
		cat("... no vpc out data\n")
		return(invisible())
	}
	if (!is_df(vpcpoints)) {
		cat("... no vpc points data\n")
		return(invisible())
	}

	vpcsmooth_default <- get_config_setting(config, "DVTY", "-", "vpc.smooth", "none")
	vpck <- sub("^OBS_", "", grep("^OBS_", names(vpcout), value=TRUE))

	for (nm in unique(vpcout$NAME)) {
		v <- vpcout[vpcout$NAME == nm, ]
		p <- vpcpoints[vpcpoints$NAME == nm, ]

		dcol <- intersect(c("DVTY", "DVID"), names(v))
		dkey <- if (length(dcol)) v[[dcol[1]]][1] else nm
		sc <- make_scale(get_config_setting(config, "VPC", nm, "scale",
		                 get_config_setting(config, "DVTY", dkey, "scale", "identity")))
		itr <- sc$itr
		logy <- sc$ylog
		vpcsmooth <- get_config_setting(config, "DVTY", dkey, "vpc.smooth", vpcsmooth_default)

		strata <- sort(unique(v$STRAT))
		nstrata <- length(strata)
		par(mfrow=c(nstrata, 1), oma=c(0, 0, 2, 0))

		for (s in strata) {
			vs <- v[v$STRAT == s, ]
			ps <- p[p$STRAT == s, ]

			pcdv <- itr(ps$PCDV)
			lo <- itr(as.matrix(vs[, paste0("SIM_", vpck, "_LO"), drop=FALSE]))
			hi <- itr(as.matrix(vs[, paste0("SIM_", vpck, "_HI"), drop=FALSE]))

			panelid <- sprintf("panel vpc %s %s", nm, s)
			cat(paste(" : ", panelid, "\n"))

			plot(ps$X, pcdv, type="n", main=NA,
			     xlab="Time", ylab="Prediction-corrected DV", log=logy,
			     ylim=range(pcdv, lo, hi, na.rm=TRUE))
			if (nstrata > 1)
				title(paste("STRAT =", s))
			points(ps$X, pcdv, pch=20, col="grey70")

			vs <- vs[order(vs$BIN), ]
			for (k in vpck) {
				klo <- itr(vs[[paste0("SIM_", k, "_LO")]])
				khi <- itr(vs[[paste0("SIM_", k, "_HI")]])
				col <- adjustcolor(if (k == "P50") "red" else "blue", 0.25)

				if (vpcsmooth == "linear" && nrow(vs) >= 3 && !anyNA(c(klo, khi))) {
					n <- nrow(vs)
					ctr <- (vs$BINMIN + vs$BINMAX) / 2
					px <- c(vs$BINMIN[1], ctr, vs$BINMAX[n])
					pidx <- c(1, 1:n, n)
					polygon(c(px, rev(px)), c(khi[pidx], rev(klo[pidx])), border=NA, col=col)
				} else {
					rect(vs$BINMIN, klo, vs$BINMAX, khi, border=NA, col=col)
				}
				lines((vs$BINMIN + vs$BINMAX) / 2, itr(vs[[paste0("OBS_", k)]]), lwd=2)
			}
		}
		title(nm, outer=TRUE)
	}
	par(mfrow=c(1, 1), oma=c(0, 0, 0, 0))
}

# Individual plots: one page per individual, all DVTY panels on the page.
plot_individuals <- function(yhatdata, config)
{
	cat("check individual plots\n")
	if (!is_df(yhatdata)) {
		cat("... no individual data\n")
		return(invisible())
	}
	if (!need_cols(yhatdata, c("ID", "TIME", "YHATDV", "YHAT", "YHATVAR"))) {
		cat("... no individual data for ID, TIME, YHATDV, YHAT, YHATVAR\n")
		return(invisible())
	}

	pnames <- names(yhatdata)
	idvid <- resolve_dvty(yhatdata)
	ihaspred <- "PRED" %in% pnames
	ivalid <- yhatdata[["YHATVAR"]] != 0
	idvtypes <- sort(unique(idvid[ivalid]))

	iscale <- setNames(lapply(idvtypes, function(dname) get_scale(config, "DVTY", dname)),
	                   as.character(idvtypes))
	itrans <- function(v, dname) iscale[[as.character(dname)]]$itr(as.numeric(v))

	itimelim <- range(yhatdata[ivalid, "TIME"], na.rm=TRUE)
	iylim <- setNames(lapply(idvtypes, function(dname) {
		sel <- ivalid & idvid == dname
		v <- c(itrans(yhatdata[sel, "YHATDV"], dname),
		       itrans(yhatdata[sel, "YHAT"], dname))
		if (ihaspred)
			v <- c(v, itrans(yhatdata[sel, "PRED"], dname))
		range(v, na.rm=TRUE)
	}), as.character(idvtypes))

	npanel <- length(idvtypes)
	ncol_ <- ceiling(sqrt(npanel))
	nrow_ <- ceiling(npanel / ncol_)

	# Individual descriptors for page title
	idesc <- list(STY=c("STY", "STUDY"),
	              AGE=c("AGE"),
	              WT =c("WGT", "WT", "WEIGHT", "BW"),
	              HT =c("HGT", "HT", "HEIGHT"),
	              SEX=c("SEX", "GENDER"))
	idesc <- lapply(idesc, function(n) n[n %in% pnames][1])
	idesc <- idesc[!is.na(idesc)]

	format_ind_title <- function(i)
	{
		row <- yhatdata[yhatdata[["ID"]] == i, , drop=FALSE][1, ]
		s <- sprintf("ID %s", i)
		for (lab in names(idesc)) {
			v <- row[[idesc[[lab]]]]
			s <- paste0(s, sprintf(", %s %s", lab, if (is.numeric(v)) sprintf("%.4g", v) else v))
		}
		s
	}

	for (i in unique(yhatdata[["ID"]])) {
		par(mfrow=c(nrow_, ncol_), cex=1, oma=c(0, 0, 2, 0))

		for (dname in idvtypes) {
			logy <- iscale[[as.character(dname)]]$ylog
			ylim <- iylim[[as.character(dname)]]
			t <- get_config_setting(config, "DVTY", dname, "name", sprintf("data type %s", dname))

			panelid <- sprintf("panel individ %s %s", i, dname)
			cat(paste(" : ", panelid, "\n"))

			sel <- ivalid & idvid == dname & yhatdata[["ID"]] == i
			plot(x=NA, y=NA, type="n", main=t, xlab="TIME", ylab="DV, YHAT, PRED",
			     xlim=itimelim, ylim=ylim, log=logy)
			grid()

			if (any(sel, na.rm=TRUE)) {
				x <- yhatdata[sel, "TIME"]
				dv <- itrans(yhatdata[sel, "YHATDV"], dname)
				yhat <- itrans(yhatdata[sel, "YHAT"], dname)
				if (ihaspred)
					plot_session_lines(x, itrans(yhatdata[sel, "PRED"], dname), col="blue", lty=2)
				plot_session_lines(x, yhat, col="red")
				points(x=x, y=dv, col="black", pch=16)
			} else {
				text(x=mean(itimelim),
				     y=if (logy == "y") sqrt(prod(ylim)) else mean(ylim),
				     labels="no data")
			}
		}
		title(format_ind_title(i), outer=TRUE)
	}
	par(mfrow=c(1, 1), oma=c(0, 0, 0, 0))
}

# ==============================================================================
# 4. Main entry point
# ==============================================================================

plot_names <- c("iterations", "covariates", "yhat", "npde", "profiles", "vpc", "individuals")

openpmx_graphics <- function(filename, datafile=NULL, only=NULL)
{
	if (!is.null(only) && length(bad <- setdiff(only, plot_names)))
		stop(sprintf("unknown plot \"%s\"; choose from: %s",
		             paste(bad, collapse=","), paste(plot_names, collapse=", ")))
	want <- function(nm) is.null(only) || nm %in% only

	pdffile <- paste0(filename, if (!is.null(only)) paste0(".", paste(only, collapse="+")), ".pdf")
	cat(sprintf("output \"%s\"\n", pdffile))

	inputs <- load_run_inputs(filename, datafile)
	print_input_summary(inputs)

	pdf(pdffile, width=11.69, height=8.27)  # A4 landscape
	on.exit(try(dev.off(), silent=TRUE), add=TRUE)

	config <- inputs$config
	if (want("iterations"))  plot_param_iterations(inputs$ext)
	if (want("covariates"))  plot_cov_vs_eta(inputs$cov, inputs$phi, config)
	if (want("yhat"))        plot_yhat_diagnostics(inputs$yhat, config)
	if (want("npde"))        plot_npde_diagnostics(inputs$npde, config)
	if (want("profiles"))    plot_likelihood_profiles(inputs$profiles, inputs$covlimits)
	if (want("vpc"))         plot_vpc(inputs$vpcout, inputs$vpcpoints, config)
	if (want("individuals")) plot_individuals(inputs$yhat, config)

	cat("done\n")
	invisible(pdffile)
}

if (sys.nframe() == 0L) {
	args <- commandArgs(trailingOnly=TRUE)
	# --only=<plot>[,<plot>...] selects plots; remaining args are positional
	isflag <- grepl("^--only=", args)
	only <- if (any(isflag))
		strsplit(sub("^--only=", "", args[isflag][1]), ",")[[1]] else NULL
	args <- args[!isflag]
	filename <- args[1]   # run name / control file; all output files share this stem
	datafile <- if (length(args) >= 2L) args[2] else NULL  # optional dataset
	openpmx_graphics(filename, datafile, only)
}
