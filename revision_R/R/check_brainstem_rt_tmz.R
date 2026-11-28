# Standalone check: brainstem/pons lesion HR before and after adjustment for RT + TMZ
# Input: data/MS_GBM_all25_with_exclusions.csv (all 25 published cases, before exclusions)
# Steps: 25 cases -> 21 OS-evaluable -> 17 with known RT + TMZ status
library(survival)
d <- read.csv("data/MS_GBM_all25_with_exclusions.csv", stringsAsFactors = FALSE)
cat("All cases:", nrow(d), "\n")

ev <- d[d$OS_evaluable %in% c(TRUE, "True"), ]
cat("OS-evaluable:", nrow(ev), " deaths:", sum(ev$OS_event), "\n")
cat("Unknown RT+TMZ among evaluable:", paste(ev$CaseID[!ev$RT_TMZ %in% c("Yes", "No")], collapse = ", "), "\n")

cc <- ev[ev$RT_TMZ %in% c("Yes", "No"), ]
cc$rt_tmz <- as.integer(cc$RT_TMZ == "Yes")
cat("Complete cases:", nrow(cc), " deaths:", sum(cc$OS_event),
    " brainstem lesion:", sum(cc$Brainstem), "\n\n")
print(table(Brainstem = cc$Brainstem, RT_TMZ = cc$RT_TMZ))

show <- function(fit, label) {
  s <- summary(fit)
  cat(sprintf("%-45s HR %.2f (%.2f-%.2f), Wald P = %.3f\n", label,
              s$conf.int["Brainstem", 1], s$conf.int["Brainstem", 3],
              s$conf.int["Brainstem", 4], s$coefficients["Brainstem", 5]))
}
cat("\n")
show(coxph(Surv(OS_time_months, OS_event) ~ Brainstem, data = ev, ties = "efron"),
     "Unadjusted, 21 evaluable")
show(coxph(Surv(OS_time_months, OS_event) ~ Brainstem, data = cc, ties = "efron"),
     "Unadjusted, same 17 complete cases")
show(coxph(Surv(OS_time_months, OS_event) ~ Brainstem + rt_tmz, data = cc, ties = "efron"),
     "Adjusted for RT + TMZ, 17 complete cases")
