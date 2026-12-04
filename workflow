# stimating the Start of Treatment Benefit (SOT) Based on Kaplan–Meier Curves**

The complete workflow consists of the following four steps:

1. Extract coordinates from published Kaplan–Meier (KM) curves using **GetData Graph Digitizer**.
2. Reconstruct approximate individual patient data (IPD) from the extracted curve coordinates and numbers at risk using `IPDfromKM`.
3. Determine the start of treatment benefit (SOT) based on the Akaike information criterion (AIC) and perform bootstrap resampling. 
4. Perform landmark analysis using the estimated SOT as the landmark time to estimate the hazard ratio after the onset of treatment benefit (post-HR).

## **Step 1. Extract KM Curve Coordinates Using GetData Graph Digitizer**

Software download: [GetData Graph Digitizer](http://getdata-graph-digitizer.com/download.php?utm_source=chatgpt.com)

### **1.1 Prepare the KM Curve Images**

1. Obtain the KM curve images from the published PDF files at the highest possible resolution.
2. Retain the complete x-axis, y-axis, tick labels, and survival curves.
3. Crop out irrelevant elements, such as figure legends, main text, and page headers, without removing the endpoints of the coordinate axes.
4. Record the time unit of the x-axis, such as months, weeks, or years. The same time unit must be used throughout the subsequent analyses.

### **1.2 Open the Images in GetData**

1. Open the prepared KM curve image in GetData.
2. Zoom in to ensure that the survival curves, tick marks, and coordinate axes are clearly visible.
3. If the image is tilted, correct its orientation before digitization. Misaligned coordinate axes may introduce systematic errors.

### **1.3 Calibrate the Coordinate Axes**

Access the coordinate or scale calibration function and calibrate the x-axis and y-axis separately.

#### **X-axis: Follow-up Time**

1. Select two well-separated positions with clearly labeled values on the x-axis, such as `0` and `24` months.
2. Click the corresponding positions and enter their actual numerical values.

#### **Y-axis: Survival Probability**

1. Select two well-separated tick marks on the y-axis, such as `0` and `1.0`, or `0%` and `100%`.
2. Click the corresponding positions and enter their actual numerical values.

### **1.4 Extract the KM Curves Separately for Each Treatment Group**

Use the manual Point Capture Mode in GetData.

Perform the following procedures separately for the control and treatment groups:

1. Create or switch to the data series corresponding to the relevant group.
2. Capture points along the KM step curve from left to right.
3. Ensure that the extracted points cover the starting point, each noticeable decline, plateau transition points, and the endpoint of the curve.
4. For vertical drops, points immediately before and after the drop may be recorded. Avoid capturing excessive points along the vertical segment.
5. Ensure that the extracted points are generally ordered by increasing follow-up time.

Export the curve coordinates separately for each group, for example:

```text
control_coordinates.csv
treatment_coordinates.csv
```

### **1.5 Export and Organize the Coordinate Data**

GetData allows users to copy the extracted coordinates or export them in formats such as TXT and XLS. It is recommended to export the data as tab-separated or comma-separated text and subsequently organize them into CSV files.

The input files for `IPDfromKM::preprocess()` should contain only two columns:

```csv
time,surv
0,1.000
2.1,0.975
4.8,0.912
7.3,0.846
```

The following requirements should be satisfied:

- The first column represents follow-up time, and the second column represents survival probability.
- Follow-up times should be arranged in ascending order.
- Survival probabilities should be non-increasing over time.
- Survival probabilities should be expressed on a scale from 0 to 1. If the original values are expressed as percentages, divide them by 100.

The following R code can be used to check the extracted data:

```r
control_xy <- read.csv("control_coordinates.csv")
treat_xy   <- read.csv("treatment_coordinates.csv")

stopifnot(ncol(control_xy) == 2L, ncol(treat_xy) == 2L)

stopifnot(all(diff(control_xy[[1]]) >= 0))
stopifnot(all(diff(treat_xy[[1]]) >= 0))

stopifnot(all(control_xy[[2]] >= 0 & control_xy[[2]] <= 1))
stopifnot(all(treat_xy[[2]] >= 0 & treat_xy[[2]] <= 1))

plot(
  control_xy,
  type = "s",
  xlab = "Time",
  ylab = "Survival Probability"
)

lines(treat_xy, type = "s", col = 2)
```

### **1.6 Manually Record the Numbers at Risk**

GetData is used to extract the coordinates of the KM curves.

The numbers at risk displayed below the KM curves should be manually extracted from the original publication.

Create a file named `risk_table.csv` containing three columns: `trisk`, `radio`, and `radioplus`.

```r
# Follow-up time points
trisk <- c(0, 3, 6, 9, 12)

# Numbers at risk in the control group
radio <- c(120, 105, 88, 70, 55)

# Numbers at risk in the treatment group
radioplus <- c(118, 108, 93, 79, 64)
```

## **Step 2. Reconstruct Approximate Individual Patient Data Using IPDfromKM**

### **2.1 Load the Required R Packages**

```r
# Load R packages
library("IPDfromKM")
library("ggplot2")
library("survival")
library("survminer")
library("survivalROC")
library(segmented)
library(ggplot2)
```

### **2.2 Load the Input Data**

```r
# Load coordinate data
df <- read.csv(
  "control_coordinates.csv",
  header = TRUE,
  sep = ","
)

df1 <- read.csv(
  "treatment_coordinates.csv",
  header = TRUE,
  sep = ","
)

# Load numbers at risk
radiationdata <- read.csv(
  "risk_table.csv",
  header = TRUE,
  sep = ","
)
```

### **2.3 Generate Reconstructed Individual Patient Data**

```r
# Generate reconstructed individual patient data

pre_radio <- preprocess(
  dat = df,
  trisk = radiationdata$trisk,
  nrisk = radiationdata$radio,
  totalpts = NULL,
  maxy = 1
)

pre_radio_plus <- preprocess(
  dat = df1,
  trisk = radiationdata$trisk,
  nrisk = radiationdata$radioplus,
  totalpts = NULL,
  maxy = 1
)

est_radio <- getIPD(
  prep = pre_radio,
  armID = 0,
  tot.event = NULL
)

est_radio_plus <- getIPD(
  prep = pre_radio_plus,
  armID = 1,
  tot.event = NULL
)

# Visual assessment of reconstruction
plot(est_radio)
plot(est_radio_plus)

# Extract reconstructed IPD
group1 <- est_radio$IPD
group2 <- est_radio_plus$IPD

# Export reconstructed survival data
write <- function(name1, name2) {
  write.table(
    group1,
    file = paste0(name1, ".csv")
  )

  write.table(
    group2,
    file = paste0(name2, ".csv")
  )
}

write(
  name1 = "control_survival_data",
  name2 = "treatment_survival_data"
)

# Generate survival reports
survreport(
  ipd1 = est_radio$IPD,
  ipd2 = est_radio_plus$IPD,
  arms = 2,
  interval = 8,
  s = c(0.50, 0.75, 0.95)
)
```

### **2.4 Generate Reconstructed Kaplan–Meier Curves**

```r
# Fit the reconstructed Kaplan–Meier curves

group1 <- read.csv(
  "control_survival_data.csv",
  header = TRUE,
  sep = " "
)

group2 <- read.csv(
  "treatment_survival_data.csv",
  header = TRUE,
  sep = " "
)

# Combine the two treatment groups
group <- rbind(group1, group2)

# Fit the Kaplan–Meier model
fit <- survfit(
  Surv(time, status) ~ treat,
  data = group
)

ggsurvplot(fit)

# Visualize the reconstructed survival curves
km <- ggsurvplot(
  fit,
  palette = c("#E7B800", "#2E9FDF"),
  risk.table = FALSE,
  pval = TRUE,
  conf.int = TRUE,
  xlab = "Months",
  ncensor.plot = FALSE,
  ncensor.plot.height = 0.45,
  break.x.by = 2,
  break.y.by = 0.1,
  xlim = c(0, 30),
  ylim = c(0, 1)
)

km

# Extract Kaplan–Meier estimates
fitnew <- cbind(
  fit$time,
  fit$n.risk,
  fit$n.event,
  fit$n.censor,
  fit$surv,
  fit$lower,
  fit$upper
)

# Export Kaplan–Meier estimates
write.table(
  fitnew,
  "km data.xlsx",
  sep = "\t",
  row.names = FALSE,
  col.names = TRUE,
  quote = TRUE
)
```

## **Step 3. Estimate the Start of Treatment Benefit (SOT)**

### **3.1 Generate Candidate Change Points**

```r
get_cut_seq <- function(data, n = 200) {
  event_times <- data$time[
    data$status == 1 & data$x == 1
  ]
  if (length(event_times) < 2) {
    stop("Not enough events in treatment arm.")
  }
  # Exclude the earliest 5% and latest 5% of event times
  q_range <- quantile(
    event_times,
    probs = c(0.05, 0.95)
  )
  filtered_times <- event_times[
    event_times >= q_range[1] &
    event_times <= q_range[2]
  ]
  max_time_treatment <- max(
    data$time[data$x == 1]
  )
  max_time_control <- max(
    data$time[data$x == 0]
  )
  max_time <- max(
    max_time_treatment,
    max_time_control
  )
  # Specify an upper time limit, which can be modified as needed
  time_limit <- 12
  valid_times <- filtered_times[
    filtered_times <= time_limit
  ]
  if (length(valid_times) < 2) {
    stop(
      "Not enough valid events in the early follow-up period."
    )
  }
  # Generate equally spaced candidate change points
  cut_seq <- seq(
    min(valid_times),
    max(valid_times),
    length.out = n
  )
  return(cut_seq)
}
```

### **3.2 Estimate SOT Based on AIC Using Delayed-Effect and Crossover-Effect Models**.

#### **Fit the Piecewise Cox Models**

```r
# ---------- Construct piecewise data and fit the model ----------

# Delayed-effect model
fit_split_model1 <- function(data, cut) {

  data_split <- survSplit(
    Surv(time, status) ~ .,
    data = data,
    cut = cut,
    episode = "phase"
  )
  data_split$phase <- factor(
    data_split$phase,
    levels = c(1, 2),
    labels = c("early", "late")
  )
  data_split$x_late <- ifelse(
    data_split$phase == "late",
    data_split$x,
    0
  )
  fit <- coxph(
    Surv(tstart, time, status) ~ x_late,
    data = data_split
  )
  coefs <- coef(fit)
  beta_late <- coefs["x_late"]
  HR_late <- exp(beta_late)
  # Retain only models with a late-period HR below 1
  if (HR_late >= 1) {
    return(NULL)
  }
  HR_early <- 1
  return(list(
    fit = fit,
    split_data = data_split,
    HR_late = HR_late,
    coef = coefs
  ))
}

# Crossover-effect model
fit_split_model2 <- function(data, cut) {
  data_split <- survSplit(
    Surv(time, status) ~ .,
    data = data,
    cut = cut,
    episode = "phase"
  )
  data_split$phase <- factor(
    data_split$phase,
    levels = c(1, 2),
    labels = c("early", "late")
  )
  fit <- coxph(
    Surv(tstart, time, status) ~ x * phase,
    data = data_split
  )
  coefs <- coef(fit)
  beta_x <- coefs["x"]
  beta_interaction <- if (
    "x:phaselate" %in% names(coefs)
  ) {
    coefs["x:phaselate"]
  } else {
    0
  }
  HR_early <- exp(beta_x)
  HR_late <- exp(beta_x + beta_interaction)
  # Retain only models with an early-period HR above 1
  # and a late-period HR below 1
  if (HR_early <= 1 || HR_late >= 1) {
    return(NULL)
  }
  return(list(
    fit = fit,
    split_data = data_split,
    HR_late = HR_late
  ))
}
```

#### **Identify the Optimal Change Point Based on AIC**

```r
# ---------- Identify the optimal change point ----------

scan_cutpoints <- function(data, cut_seq, model = NULL) {
  aic_list <- c()
  used_cut <- c()
  for (cut in cut_seq) {
    res <- tryCatch({
      if (model == "delayed") {
        fit_split_model1(data, cut)
      } else if (model == "cross") {
        fit_split_model2(data, cut)
      } else {
        stop(
          "Invalid model type. Use 'delayed' or 'cross'."
        )
      }
    }, error = function(e) NULL)
    if (is.null(res) || is.null(res$fit)) {
      next
    }
    aic_val <- tryCatch({
      AIC(res$fit)
    }, error = function(e) NA)
    if (!is.na(aic_val)) {
      aic_list <- c(aic_list, aic_val)
      used_cut <- c(used_cut, cut)
    }
  }
  result <- data.frame(
    cut = used_cut,
    AIC = aic_list
  )
  return(result)
}
```

### **3.3 Perform Bootstrap Resampling**

Bootstrap resampling is performed to quantify the uncertainty associated with the estimated SOT.

```r
# ---------- Bootstrap resampling ----------
bootstrap_cut_ci <- function(
    data,
    cut_seq = NULL,
    B = 1000,
    conf_level = 0.95,
    verbose = TRUE,
    model = NULL,
    n_cut = 200
) {
  best_cuts <- numeric(B)
  if (verbose) {
    pb <- txtProgressBar(0, B, style = 3)
  }
  for (b in 1:B) {
    set.seed(100 + b)
    # Sample individuals with replacement
    boot_idx <- sample(
      1:nrow(data),
      replace = TRUE
    )
    boot_data <- data[boot_idx, ]
    # Generate candidate change points
    this_cut_seq <- tryCatch({
      if (is.null(cut_seq)) {
        get_cut_seq(boot_data, n = n_cut)
      } else {
        cut_seq
      }
    }, error = function(e) {
      NA
    })
    # Skip unsuccessful bootstrap replicates
    if (any(is.na(this_cut_seq))) {
      best_cuts[b] <- NA
      if (verbose) {
        setTxtProgressBar(pb, b)
      }
      next
    }
    # Fit the selected model across candidate change points
    res <- try(
      scan_cutpoints(
        boot_data,
        this_cut_seq,
        model = model
      ),
      silent = TRUE
    )
    # Select the change point with the minimum AIC
    if (!inherits(res, "try-error") && nrow(res) > 0) {
      min_row <- res[which.min(res$AIC), ]
      best_cuts[b] <- min_row$cut
    } else {
      best_cuts[b] <- NA
    }
    if (verbose) {
      setTxtProgressBar(pb, b)
    }
  }
  # Remove unsuccessful bootstrap estimates
  best_cuts <- na.omit(best_cuts)
  # Calculate the percentile-based confidence interval
  ci <- quantile(
    best_cuts,
    probs = c(
      (1 - conf_level) / 2,
      1 - (1 - conf_level) / 2
    )
  )
  return(list(
    bootstrap_cuts = best_cuts,
    ci = ci,
    mean = mean(best_cuts),
    median = median(best_cuts),
    se = sd(best_cuts),
    n_success = length(best_cuts)
  ))
}
```

#### **Run the Bootstrap Procedure**
```r
# ---------- Run the bootstrap procedure ----------
group1 <- read.csv(
  "control_survival_data.csv",
  header = TRUE,
  sep = " "
)
group2 <- read.csv(
  "treatment_survival_data.csv",
  header = TRUE,
  sep = " "
)
# Combine the reconstructed survival data
group <- rbind(group1, group2)
# Rename the treatment indicator
colnames(group)[3] <- "x"
# For the delayed-effect model
boot_result <- bootstrap_cut_ci(
  group,
  model = "delayed",
  B = 1000
)
# Alternatively, for the crossover-effect model
boot_result <- bootstrap_cut_ci(
  group,
  model = "cross",
  B = 1000
)
# Extract the estimated SOT and its 95% confidence interval
cut_opt <- boot_result$median

ci_lower <- as.numeric(boot_result$ci[1])
ci_upper <- as.numeric(boot_result$ci[2])
```

## **Step 4. Estimate the Hazard Ratio After SOT Using Landmark Analysis**

### **4.1 Estimate the Post-SOT Hazard Ratio (Post-HR)**

The estimated SOT is used as the landmark time to quantify the treatment effect after the onset of treatment benefit.

```r
fit_landmark_dual_model <- function(data, landmark_time) {

  # Retain individuals who remain at risk beyond the landmark time
  late_data <- data[
    data$time > landmark_time,
  ]

  # Recalculate follow-up time relative to the landmark time
  late_data$time_lm <- late_data$time - landmark_time

  # Fit a Cox proportional hazards model
  fit_late <- coxph(
    Surv(time_lm, status) ~ x,
    data = late_data
  )

  # Estimate the post-SOT hazard ratio
  HR_late <- exp(coef(fit_late))

  # Calculate the 95% confidence interval
  ci_late <- confint(fit_late)

  HR_late_ci_lower <- exp(ci_late[1, 1])
  HR_late_ci_upper <- exp(ci_late[1, 2])

  return(list(
    HR_late = HR_late,
    HR_late_ci_lower = HR_late_ci_lower,
    HR_late_ci_upper = HR_late_ci_upper
  ))
}

# Perform landmark analysis using the estimated SOT
model_res <- fit_landmark_dual_model(
  group,
  landmark_time = cut_opt
)

# Report the post-SOT hazard ratio and its confidence interval
cat(
  "Post-SOT HR: ",
  round(model_res$HR_late, 2),
  "\n"
)

cat(
  "Post-SOT HR Lower 95% CI: ",
  round(model_res$HR_late_ci_lower, 2),
  "\n"
)

cat(
  "Post-SOT HR Upper 95% CI: ",
  round(model_res$HR_late_ci_upper, 2),
  "\n"
)
```


