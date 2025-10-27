# -*- coding: utf-8 -*-
# ---
# jupyter:
#   jupytext:
#     formats: ipynb,R:light
#     text_representation:
#       extension: .R
#       format_name: light
#       format_version: '1.5'
#       jupytext_version: 1.18.1
#   kernelspec:
#     display_name: R
#     language: R
#     name: ir
# ---

library(ggplot2)
library(dplyr)
library(stringr)
library(stringi)
library(cowplot)

# # Load data

dat5c <- read.csv("out/dat5c.csv")
dat5c <- dat5c[,c(1,2,3,4,7,8)]
colnames(dat5c) <- c("city", "variant", "index", "count", "frac", "count_tot3")
dat5c <- mutate(dat5c, variant = replace(variant, variant == "B.1.1.28", "P.1"))
head(dat5c)

# +
linear_deconv_df_flat <- read.csv("out/linear_deconv_df_flat.csv")
linear_deconv_df_flat <- mutate(
    linear_deconv_df_flat,
    variant = replace(
        variant,
        variant == "undetermined",
        "other")
)
linear_deconv_df_flat$city <- linear_deconv_df_flat$city %>%
    str_replace(fixed("Lugano (TI)"), "Ticino") %>%
    str_replace(fixed("Zürich (ZH)"), "Zürich") %>%
    str_replace(fixed("Chur (GR)"), "Graubünden") %>%
    str_replace(fixed("Altenrhein (SG)"), "Sankt Gallen") %>%
    str_replace(fixed("Laupen (BE)"), "Bern") %>%
    str_replace(fixed("Lausanne (VD)"), "Vaud")

colnames(linear_deconv_df_flat)[1] <- "index"
head(linear_deconv_df_flat)
# -

robust_deconv_df_flat <- read.csv("out/robust_deconv_df_flat.csv")
robust_deconv_df_flat <- mutate(
    robust_deconv_df_flat,
    variant = replace(
        variant,
        variant == "undetermined",
        "other")
)
robust_deconv_df_flat$city <- robust_deconv_df_flat$city %>%
    str_replace(fixed("Lugano (TI)"), "Ticino") %>%
    str_replace(fixed("Zürich (ZH)"), "Zürich") %>%
    str_replace(fixed("Chur (GR)"), "Graubünden") %>%
    str_replace(fixed("Altenrhein (SG)"), "Sankt Gallen") %>%
    str_replace(fixed("Laupen (BE)"), "Bern") %>%
    str_replace(fixed("Lausanne (VD)"), "Vaud")
head(robust_deconv_df_flat)



merged_dat <- dat5c %>% merge(
    filter(linear_deconv_df_flat, estimate == "MSE"), 
    by = c("index", "city", "variant"),
    suffixes = c("Clinical", "MSE")
) %>% merge(
    filter(robust_deconv_df_flat, estimate == "robust"), 
    by = c("index", "city", "variant"),
    suffixes = c("", "Robust")
) 
head(merged_dat)

# ## Plot

# +
options(repr.plot.width=14, repr.plot.height=8)


line_plot <- merged_dat %>%
    ggplot() + 
        geom_point(aes(
            x=as.Date(index),
            y=fracClinical,
            color=variant,
            size=sqrt(count_tot3)
        ),
                   shape=1
                  ) +
        geom_line(aes(
            x=as.Date(index),
            y=frac,
            color=variant
        )
                  ) +
#         xlab("Date") + ylab("Relative Abundances") +
        facet_wrap(~city) +
        theme_classic(base_size = 18) +
        labs(
            x = "Date",
            y = "Relative Abundances",
            linetype = "deconvolution loss",
            size = "clinical sample size"
        )+
        scale_size_area(
            breaks=c(1,2,4),
            labels=c(1,4,16)
        ) +
        theme(legend.position = "bottom") 

line_plot
ggsave("plots/fit_plots.pdf", line_plot, width = 14, height = 8)
# -

# ### Cross correlations

# +
tt_Df <- na.omit(merged_dat)
tt_Df$index <- as.Date(tt_Df$index)

# aggregate(tt_Df, by=list(tt_Df$index, tt_Df$city, tt_Df$variant), FUN = function(x) cor(x["frac"], x["fracMSE"]))
          
tt_Df2 <- split(tt_Df, list(tt_Df$city, tt_Df$variant))

ccfs <- lapply(tt_Df2, function(x) {
    if (nrow(x) >0){
        vals <- with(x, ccf(fracClinical, frac, plot = FALSE, lag.max = 7))
        
        nclin <- sum(x$count_tot3)
        n <- nrow(x)
        out <- as.data.frame(t(c(n, nclin, vals$acf)))
        colnames(out) <- c("n", "nclin", vals$lag)
        return(out)
    }
    
})
ccfs_df <- Reduce(function(...) rbind(...), ccfs)

# apply(ccfs_df[,3:ncol(ccfs_df)], 2, weighted.mean, weights=ccfs_df$n)

# barplot(apply(ccfs_df[,3:ncol(ccfs_df)], 2, weighted.mean, weights=sqrt(ccfs_df$nclin)))



# +
options(repr.plot.width=17, repr.plot.height=6)


cross_corr <- function(dt, tt_Df){
    tt_Df2 <- tt_Df
    tt_Df2$index <- tt_Df2$index - dt
    tt_Df3 <- merge(tt_Df, tt_Df2, by = c("index", "city", "variant"))
    return(tt_Df3)
}

dts <- -30:30

MSEccf <- unlist(lapply(dts, function(x) {
    cordf <- cross_corr(x, tt_Df)
    summary(lm(cordf$fracMSE.x ~ cordf$fracClinical.y, weights = sqrt(cordf$count_tot3.y)))$r.squared
}))

ROBccf <- unlist(lapply(dts, function(x) {
    cordf <- cross_corr(x, tt_Df)
    summary(lm(cordf$frac.x ~ cordf$fracClinical.y, weights = sqrt(cordf$count_tot3.y)))$r.squared
}))

MSEmod1 <- lm(MSEccf ~ I(dts^2) + dts)
ROBmod1 <- lm(ROBccf ~ I(dts^2) + dts)

max_MSE <- -MSEmod1$coefficients[3]/(2*MSEmod1$coefficients[2])
max_ROB <- -ROBmod1$coefficients[3]/(2*ROBmod1$coefficients[2])
max_MSE
sum(MSEmod1$coefficients * c(1, max_MSE^2, max_MSE))

max_ROB
sum(ROBmod1$coefficients * c(1, max_ROB^2, max_ROB))

sqrt(0.861377042949652)

ccf_plot <- ggplot() +
#     geom_point(aes(x=dts, y=MSEccf, shape="LS"), shape=1, size=2) +
#     geom_smooth(aes(x=dts, y=MSEccf, colour="LS")) +
    geom_point(aes(x=dts, y=ROBccf, shape="SL1"), shape=4, size=2) +
    geom_vline(aes(xintercept=max_ROB), linetype="dashed", color="blue") + 
    annotate("text", x=max_ROB, y=0.7, label=round(max_ROB, 2), vjust=-1, color="blue") +
    geom_line(aes(x=dts,
                  y=ROBmod1$coefficients[1] + ROBmod1$coefficients[2]*dts^2 + ROBmod1$coefficients[3]*dts, 
                 ), color="blue") + 
#     scale_y_continuous(limits=c(0.75,0.95)) +
    labs(x=expression("Delta t"), y=expression(Pearson ~ italic(r))) + 
    theme_classic(base_size = 18)
ccf_plot

# MSEmod1$coefficients
# ROBmod1$coefficients



# -

sqrt(ROBccf[dts == 3.0])

# # Model, plot

# ## Basic LM

# ### weighted by clinical sample size

# +
mod1b <- lm(
    fracClinical ~ fracMSE,
    data=merged_dat,
    weights = sqrt(merged_dat$count_tot3)
    )
summary(mod1b)

rmod1b <- lm(
    fracClinical ~ frac,
    data=merged_dat,
    weights = sqrt(merged_dat$count_tot3)
    )
summary(rmod1b)
# -

sqrt(summary(mod1b)$r.squared)
sqrt(summary(rmod1b)$r.squared)

# +
corplot1 <- ggplot(data=merged_dat, aes(x=fracMSE, y=fracClinical)) + 
    geom_point(aes(size=sqrt(count_tot3)), shape=1) +
    geom_smooth(method="lm") +
    theme_classic(base_size = 18) +
    scale_size_area(
            name="clinical sample size",
            breaks=c(1,2,4),
            labels=c(1,4,16)
    )+
    labs(x="LS deconvolved relative abundances", y="clinical relative abundances")

corplot2 <- ggplot(data=merged_dat, aes(x=frac, y=fracClinical)) + 
    geom_point(aes(size=sqrt(count_tot3)), shape=1) +
    geom_smooth(method="lm") +
    theme_classic(base_size = 18) +
    scale_size_area(
            name="clinical sample size",
            breaks=c(1,2,4),
            labels=c(1,4,16)
    ) +
    labs(x="SL1 deconvolved relative abundances", y="clinical relative abundances")


corplot1
corplot2

# +
shifted_dat <- cross_corr(3, tt_Df)
# head(ddt1)
#     summary(lm(cordf$frac.x ~ cordf$fracClinical.y, weights = sqrt(cordf$count_tot3.y)))$r.squared

corplot3 <- ggplot(data=shifted_dat, aes(x=frac.x, y=fracClinical.y)) + 
    geom_point(aes(size=sqrt(count_tot3.y)), shape=1) +
    geom_smooth(method="lm", weights = sqrt(shifted_dat$count_tot3.y)) +
    theme_classic(base_size = 18) +
    scale_size_area(
            name="clinical sample size",
            breaks=c(1,2,4),
            labels=c(1,4,16)
    )+
    labs(x="SL1 deconvolved relative abundances", y="clinical relative abundances")
corplot3
# -

# # Hyperparameters

# ### Load data

linear_deconv_df_hyperparam <- read.csv("out/linear_deconv_df_hyperparam.csv")

# +
linear_deconv_df_hyperparam_flat <- reshape2::melt(
    data= linear_deconv_df_hyperparam,
    id.vars = c("city", "k", "X"),
    measure.vars = c("B.1.1.7", "B.1.351", "P.1", "B.1.617.2", "B.1.617.1", "undetermined"),
    variable.name="variant",
    value.name="frac"
    )  %>% 
rename(index=X) %>% mutate(
    variant = str_replace(
        variant,
        "undetermined",
        "other")
)

linear_deconv_df_hyperparam_flat$city <- linear_deconv_df_hyperparam_flat$city %>%
    str_replace(fixed("Lugano (TI)"), "Ticino") %>%
    str_replace(fixed("Zürich (ZH)"), "Zürich") %>%
    str_replace(fixed("Chur (GR)"), "Graubünden") %>%
    str_replace(fixed("Altenrhein (SG)"), "Sankt Gallen") %>%
    str_replace(fixed("Laupen (BE)"), "Bern") %>%
    str_replace(fixed("Lausanne (VD)"), "Vaud")
# head(linear_deconv_df_hyperparam_flat)
# -

linear_deconv_df_hyperparam_flat2 <- dat5c %>% merge(
    linear_deconv_df_hyperparam_flat,
    by = c("index", "city", "variant"),
    suffixes = c("Clinical", "MSE")
)
linear_deconv_df_hyperparam_flat2$fracMSE <- as.numeric(linear_deconv_df_hyperparam_flat2$fracMSE)
# head(linear_deconv_df_hyperparam_flat2)

# #### rob

robust_deconv_df_hyperparam <- read.csv("out/robust_deconv_df_hyperparam2.csv")
# head(linear_deconv_df_hyperparam)
robust_deconv_df_hyperparam_flat <- reshape2::melt(
    data= robust_deconv_df_hyperparam,
    id.vars = c("city", "k", "kappa", "X"),
    measure.vars = c("B.1.1.7", "B.1.351", "P.1", "B.1.617.2", "B.1.617.1", "undetermined"),
    variable.name="variant",
    value.name="frac"
    )  %>% 
rename(index=X) %>% mutate(
    variant = replace(
        variant,
        variant == "undetermined",
        "other")
)
robust_deconv_df_hyperparam_flat$city <- robust_deconv_df_hyperparam_flat$city %>%
    str_replace(fixed("Lugano (TI)"), "Ticino") %>%
    str_replace(fixed("Zürich (ZH)"), "Zürich") %>%
    str_replace(fixed("Chur (GR)"), "Graubünden") %>%
    str_replace(fixed("Altenrhein (SG)"), "Sankt Gallen") %>%
    str_replace(fixed("Laupen (BE)"), "Bern") %>%
    str_replace(fixed("Lausanne (VD)"), "Vaud")
# head(linear_deconv_df_hyperparam_flat)

robust_deconv_df_hyperparam_flat2 <- dat5c %>% merge(
    robust_deconv_df_hyperparam_flat,
    by = c("index", "city", "variant"),
    suffixes = c("Clinical", "MSE"))
robust_deconv_df_hyperparam_flat2$fracMSE <- as.numeric(robust_deconv_df_hyperparam_flat2$fracMSE)
# head(linear_deconv_df_hyperparam_flat2)

# ### model

linear_deconv_df_hyperparam_flat2_split <- split(linear_deconv_df_hyperparam_flat2, linear_deconv_df_hyperparam_flat2$k)

linear_mods <- lapply(names(linear_deconv_df_hyperparam_flat2_split), function(k){
    t_dat <- linear_deconv_df_hyperparam_flat2_split[[k]] %>% filter(
            variant != "other"
        )
    t_mod <- lm(
        fracClinical ~ fracMSE,
        data=t_dat,
        weights = sqrt(t_dat$count_tot3)
    )
    data.frame(
                k = k,
                r.squared = summary(t_mod)["r.squared"],
                coef = coef(t_mod)[2],
                bias = weighted.mean(t_dat$fracClinical - t_dat$fracMSE, sqrt(t_dat$count_tot3), na.rm = TRUE)
            )
})
lin_mods_df <- as.data.frame(Reduce(function(...) rbind.data.frame(...), linear_mods))


robust_deconv_df_hyperparam_flat2_split <- split(robust_deconv_df_hyperparam_flat2, robust_deconv_df_hyperparam_flat2$k)
robust_deconv_df_hyperparam_flat2_split <- lapply(robust_deconv_df_hyperparam_flat2_split, function(x) split(x, x$kappa))

robust_mods <- lapply(names(robust_deconv_df_hyperparam_flat2_split), function(k){
    tt_dat <- robust_deconv_df_hyperparam_flat2_split[[k]]
    lapply(names(tt_dat), function(kappa){
        t_dat <- tt_dat[[kappa]] %>% filter(
            variant != "other"
        )
        t_mod <- lm(
            fracClinical ~ fracMSE,
            data=t_dat,
            weights = sqrt(t_dat$count_tot3)
        )
        data.frame(
                k = k,
                kappa = kappa,
                r.squared = summary(t_mod)["r.squared"],
                coef = coef(t_mod)[2],
                bias = weighted.mean(t_dat$fracClinical - t_dat$fracMSE, sqrt(t_dat$count_tot3))
            )
        })
})
robust_mods_df <- as.data.frame(Reduce(function(...) rbind.data.frame(...),
                         lapply(robust_mods, function(x) Reduce(function(...) rbind.data.frame(...), x))))


tt1 <- split(robust_mods_df, robust_mods_df$k)
Reduce(function(...) rbind(...), lapply(tt1, function(x) x[which.max(x$r.squared), ]))

# +
options(repr.plot.width=15, repr.plot.height=5)


rob_plt1 <- ggplot(data = robust_mods_df) + 
    geom_contour_filled(
     aes(
         x=as.numeric(k),
         y=as.numeric(kappa),
         z=r.squared),
     interpolate = TRUE
 ) +
    theme_classic(base_size = 18)  +
  xlab(expression("smoothing bandwidth" ~ kappa)) +
  ylab(expression("loss scale" ~ alpha)) +
 guides(fill=guide_legend("R^2")) 


rob_plt2 <- ggplot(data = robust_mods_df) + 
    geom_contour_filled(
     aes(
         x=as.numeric(k),
         y=as.numeric(kappa),
         z=bias),
     interpolate = TRUE
 ) +
    theme_classic(base_size = 18)  +
  xlab(expression("smoothing bandwidth" ~ kappa)) +
  ylab(expression("loss scale" ~ alpha)) +
 guides(fill=guide_legend("bias")) 

# plt_rob_hyperparams <- plot_grid(rob_plt1, rob_plt2, nrow = 1, labels = LETTERS[1:2], label_size = 20)
rob_plt1
ggsave("plots/plt_rob_hyperparams.pdf", rob_plt1, width=7, height = 5)
ggsave("plots/plt_rob_hyperparams.jpeg", rob_plt1, width=7, height = 5)

# +
options(repr.plot.width=15, repr.plot.height=5)


lin_plt1 <- ggplot(data = lin_mods_df) + 
    geom_line(aes(x=as.numeric(k), y=r.squared)) +
    geom_point(aes(x=as.numeric(k), y=r.squared)) + 
    xlab("bandwidth k") + ylab("R^2") + 
    theme_classic(base_size = 18)

lin_plt2 <- ggplot(data = lin_mods_df) + 
    geom_line(aes(x=as.numeric(k), y=bias)) + 
    geom_point(aes(x=as.numeric(k), y=bias)) + 
    xlab("bandwidth k") + ylab("bias") + 
    theme_classic(base_size = 18)

# plt_mse_hyperparams <- plot_grid(lin_plt1, lin_plt2, nrow=1, labels=LETTERS[1:2], label_size=20)
# plt_mse_hyperparams
# ggsave("plots/plt_mse_hyperparams.pdf", plt_mse_hyperparams, width=15, height = 5)
# -

# ## Confint plots

# +
linear_deconv3_df_boot_flat = read.csv("out/linear_deconv3_df_boot_flat.csv")

linear_deconv3_df_boot_flat <- mutate(
    linear_deconv3_df_boot_flat,
    variant = replace(
        variant,
        variant == "undetermined",
        "other")
)
linear_deconv3_df_boot_flat$city <- linear_deconv3_df_boot_flat$city %>%
    str_replace(fixed("Lugano (TI)"), "Ticino") %>%
    str_replace(fixed("Zürich (ZH)"), "Zürich") %>%
    str_replace(fixed("Chur (GR)"), "Graubünden") %>%
    str_replace(fixed("Altenrhein (SG)"), "Sankt Gallen") %>%
    str_replace(fixed("Laupen (BE)"), "Bern") %>%
    str_replace(fixed("Lausanne (VD)"), "Vaud")
head(linear_deconv3_df_boot_flat)
# -

linear_deconv_quasi2_df_flat <- read.csv("out/linear_deconv_quasi2_df_flat.csv")
linear_deconv_quasi2_df_flat <- mutate(
    linear_deconv_quasi2_df_flat,
    variant = replace(
        variant,
        variant == "undetermined",
        "other")
)
linear_deconv_quasi2_df_flat$city <- linear_deconv_quasi2_df_flat$city %>%
    str_replace(fixed("Lugano (TI)"), "Ticino") %>%
    str_replace(fixed("Zürich (ZH)"), "Zürich") %>%
    str_replace(fixed("Chur (GR)"), "Graubünden") %>%
    str_replace(fixed("Altenrhein (SG)"), "Sankt Gallen") %>%
    str_replace(fixed("Laupen (BE)"), "Bern") %>%
    str_replace(fixed("Lausanne (VD)"), "Vaud")
head(linear_deconv_quasi2_df_flat)



linear_deconv2_df_flat <- read.csv("out/linear_deconv2_quasi2_df_flat.csv")
linear_deconv2_df_flat <- mutate(
    linear_deconv2_df_flat,
    variant = replace(
        variant,
        variant == "undetermined",
        "other")
)
linear_deconv2_df_flat$city <- linear_deconv2_df_flat$city %>%
    str_replace(fixed("Lugano (TI)"), "Ticino") %>%
    str_replace(fixed("Zürich (ZH)"), "Zürich") %>%
    str_replace(fixed("Chur (GR)"), "Graubünden") %>%
    str_replace(fixed("Altenrhein (SG)"), "Sankt Gallen") %>%
    str_replace(fixed("Laupen (BE)"), "Bern") %>%
    str_replace(fixed("Lausanne (VD)"), "Vaud")
head(linear_deconv2_df_flat)

# +
options(repr.plot.width=15, repr.plot.height=14)


ciplt1 <- 
linear_deconv_quasi2_df_flat %>% 
    reshape2::dcast(city + variant + X  ~ estimate, value.var="frac") %>% 
ggplot(data=.) + 
    geom_line(
     aes(
         x = as.Date(X),
         y = MSE, 
         color=variant
     )) + 
    geom_ribbon(
     aes(
         x = as.Date(X),
         ymin = Wald_lower,
         ymax = Wald_upper, 
         fill=variant
     ),
    alpha=0.3) +
    facet_wrap(~city, ncol=1) +
    theme_classic(base_size = 18) +
    labs(x="Date", y="Relative Abundances") +
    theme(legend.position = "bottom")

ciplt2 <- 
linear_deconv2_df_flat %>% 
    reshape2::dcast(city + variant + X  ~ estimate, value.var="frac") %>% 
ggplot(data=.) + 
    geom_line(
     aes(
         x = as.Date(X),
         y = MSE, 
         color=variant
     )) + 
    geom_ribbon(
     aes(
         x = as.Date(X),
         ymin = boot::inv.logit(Wald_lower),
         ymax = boot::inv.logit(Wald_upper), 
         fill=variant
     ),
    alpha=0.3) +
    facet_wrap(~city, ncol=1) +
    theme_classic(base_size = 18) +
    labs(x="Date", y="Relative Abundances") +
    theme(legend.position = "bottom")

ciplt3 <- 
linear_deconv3_df_boot_flat %>% 
    reshape2::dcast(city + variant + index ~ estimate, value.var="frac") %>% 
ggplot(data=.) + 
    geom_line(
        data = linear_deconv_df_flat[linear_deconv_df_flat$estimate=="MSE",],
     aes(
         x = as.Date(index),
         y = frac, 
         color=variant
     )) + 
    geom_ribbon(
     aes(
         x = as.Date(index),
         ymin = lower,
         ymax = upper, 
         fill=variant
     ),
    alpha=0.3) +
    facet_wrap(~city, ncol=1) +
    theme_classic(base_size = 18) +
    labs(x="Date", y="Relative Abundances") +
    theme(legend.position = "bottom")

plot_grid(ciplt1, ciplt2, ciplt3, nrow = 1, labels=LETTERS[1:3], label_size = 20)
ggsave("plots/confint_plt1.pdf", width = 15, height = 14)

# +
library(tidyverse)
linear_deconv2_df_wide <- linear_deconv2_df_flat %>%
  pivot_wider(names_from = estimate, values_from = frac)
colnames(linear_deconv2_df_wide)[1] <- "index"

linear_deconv3_df_boot_wide <- linear_deconv3_df_boot_flat %>% 
    reshape2::dcast(city + variant + index ~ estimate, value.var="frac")

# +
merged_deconv_df <- merge(linear_deconv2_df_wide, linear_deconv3_df_boot_wide, on=list("city", "index", "variant", "estimate"))
merged_deconv_df <- merged_deconv_df %>% 
    filter(variant != "other") %>%
    mutate(
        Wald_lower = boot::inv.logit(Wald_lower),
        Wald_upper = boot::inv.logit(Wald_upper),
        )

calculate_intersection <- function(lower1, upper1, lower2, upper2) {
  inter_lower <- max(lower1, lower2)
  inter_upper <- min(upper1, upper2)
  if (inter_lower <= inter_upper) {
    return(inter_upper - inter_lower)
  } else {
    return(NA)
  }
}

calculate_union <- function(lower1, upper1, lower2, upper2) {
  union_lower <- min(lower1, lower2)
  union_upper <- max(upper1, upper2)
  return(union_upper - union_lower)
}

merged_deconv_df <- merged_deconv_df %>%
  rowwise() %>%
  mutate(
    intersection_length = calculate_intersection(lower, upper, Wald_lower, Wald_upper),
    union_length = calculate_union(lower, upper, Wald_lower, Wald_upper)
  ) %>%
  ungroup()

merged_deconv_df$overlap <- merged_deconv_df$intersection_length / merged_deconv_df$union_length
merged_deconv_df$overlap2 <- merged_deconv_df$intersection_length / (merged_deconv_df$upper - merged_deconv_df$lower)
merged_deconv_df$overlap3 <- merged_deconv_df$intersection_length / (merged_deconv_df$Wald_upper - merged_deconv_df$Wald_lower)


summary(merged_deconv_df$overlap)
summary(merged_deconv_df$overlap2)
summary(merged_deconv_df$overlap3)


# +
options(repr.plot.width=15, repr.plot.height=14)


ciplt1 <- 
linear_deconv_quasi2_df_flat %>% 
    reshape2::dcast(city + variant + X  ~ estimate, value.var="frac") %>% 
    filter(variant != "other") %>%
ggplot(data=.) + 
    geom_line(
     aes(
         x = as.Date(X),
         y = MSE, 
         color=variant
     )) + 
    geom_ribbon(
     aes(
         x = as.Date(X),
         ymin = Wald_lower,
         ymax = Wald_upper, 
         fill=variant
     ),
    alpha=0.3) +
    facet_wrap(~city, ncol=1) +
    theme_classic(base_size = 18) +
    labs(x="Date", y="Relative Abundances") +
    theme(legend.position = "bottom")

ciplt2 <- 
linear_deconv2_df_flat %>% 
    reshape2::dcast(city + variant + X  ~ estimate, value.var="frac") %>% 
    filter(variant != "other") %>%
ggplot(data=.) + 
    geom_line(
     aes(
         x = as.Date(X),
         y = MSE, 
         color=variant
     )) + 
    geom_ribbon(
     aes(
         x = as.Date(X),
         ymin = boot::inv.logit(Wald_lower),
         ymax = boot::inv.logit(Wald_upper), 
         fill=variant
     ),
    alpha=0.3) +
    facet_wrap(~city, ncol=1) +
    theme_classic(base_size = 18) +
    labs(x="Date", y="Relative Abundances") +
    theme(legend.position = "bottom")

ciplt3 <- 
linear_deconv3_df_boot_flat %>% 
    reshape2::dcast(city + variant + index ~ estimate, value.var="frac") %>% 
    filter(variant != "other") %>%
ggplot(data=.) + 
    geom_line(
        data = linear_deconv_df_flat[
            (linear_deconv_df_flat$estimate=="MSE") &
            (linear_deconv_df_flat$variant!="other")
            ,],
     aes(
         x = as.Date(index),
         y = frac, 
         color=variant
     )) + 
    geom_ribbon(
     aes(
         x = as.Date(index),
         ymin = lower,
         ymax = upper, 
         fill=variant
     ),
    alpha=0.3) +
    facet_wrap(~city, ncol=1) +
    theme_classic(base_size = 18) +
    labs(x="Date", y="Relative Abundances") +
    theme(legend.position = "bottom")

tmp_leg <- cowplot::get_legend(ciplt2)
ciplt_tot <- plot_grid(
    ciplt1 + theme(legend.position = "none"),
    ciplt2 + theme(legend.position = "none"),
    ciplt3 + theme(legend.position = "none"),
    nrow = 1, labels=LETTERS[1:3], label_size = 20)
plot_grid(ciplt_tot, tmp_leg, nrow = 2, rel_heights = c(18,1))
ggsave("plots/confint_plt2.pdf", width = 15, height = 14)
# -

library(patchwork)

# +
ciplt2b <- ciplt2 + facet_wrap(~city, nrow=2) + theme_bw() + theme(legend.position="bottom")
ciplt3b <- ciplt3 + facet_wrap(~city, nrow=2) + theme_bw() + theme(legend.position="none")

ciplt3b / ciplt2b / 
  plot_annotation(tag_levels = list(c("A", "B")))  # Add labels B, C, D


ggsave("plots/figure_2.pdf", width = 15, height = 14)
ggsave("plots/figure_2.png", width = 15, height = 14)
# -



# # Composite plot

# +
options(repr.plot.width=15, repr.plot.height=8)

corplots <- plot_grid(
    corplot1 + 
        theme(legend.position="none") +
        labs(x="LS", y="clinical"),
    corplot2 + 
        theme(legend.position="none") + 
        labs(x="SL1", y="clinical"),
    ncol=1,
    labels=LETTERS[2:3], label_size=20
)
line_plot_leg <- cowplot::get_legend(line_plot)
comp_plt1 <- plot_grid(
    line_plot + theme(legend.position="none"),
    corplots,
    rel_widths=c(2.5,1),
    labels=LETTERS[1], label_size=20
)

full_plot1 <- plot_grid(comp_plt1, line_plot_leg, ncol=1, rel_heights=c(5,1))
full_plot1
#         line_plot

# -

fig1a <- png::readPNG("plots/fig1a.png")
fig1agrob <- grid::rasterGrob(fig1a)
plot_grid(fig1agrob)

# +
options(repr.plot.width=15, repr.plot.height=8)

line_plot_fin <- line_plot + 
    theme_bw() + 
    theme(legend.position="bottom")
ccf_plot_fin <- ccf_plot + 
    theme_bw() + 
    labs(
    x = expression(Delta * t),
    y = expression(R^2)
  )

corplot3_fin <- corplot3 + 
    theme_bw() + 
    theme(legend.position="none") +
    labs(x="deconvolved", y="clinical")
# Arrange the plots using patchwork
combined_plot <- (line_plot_fin | (ccf_plot_fin / corplot3_fin)) +
  plot_layout(widths = c(3, 1), heights = c(1, 1, 1)) +
  plot_annotation(tag_levels = list(c("B", "C", "D")))

# Print the combined plot
print(fig1agrob + combined_plot)

# ggsave("plots/figure_1.pdf", combined_plot, width = 14, height = 7)
# ggsave("plots/figure_1.png", combined_plot, width = 14, height = 7)


# +
options(repr.plot.width=15, repr.plot.height=12)


(plot_grid(fig1agrob)  / combined_plot) +
  plot_layout(heights = c(1.3, 1)) +
  plot_annotation(tag_levels = list(c("A", "B", "C", "D")))


# +
options(repr.plot.width=15, repr.plot.height=8)

line_plot_fin <- line_plot + 
    theme_bw() + 
    theme(legend.position="bottom")
ccf_plot_fin <- ccf_plot + 
    theme_bw() + 
    labs(
    x = expression(Delta * t),
    y = expression(R^2)
  )

corplot3_fin <- corplot3 + 
    theme_bw() + 
    theme(legend.position="none") +
    labs(x="deconvolved", y="clinical")
# Arrange the plots using patchwork
combined_plot <- (line_plot_fin | (ccf_plot_fin / corplot3_fin)) +
  plot_layout(widths = c(3, 1), heights = c(1, 1)) +
  plot_annotation(tag_levels = list(c("B", "C", "D")))

# Print the combined plot
print(combined_plot)

ggsave("plots/figure_1.pdf", combined_plot, width = 14, height = 7)
ggsave("plots/figure_1.png", combined_plot, width = 14, height = 7)


# +
options(repr.plot.width=15, repr.plot.height=8)

corplots <- plot_grid(
    ccf_plot + 
    theme_light() + 
        theme(legend.position="none") +
        labs(
    x = expression(Delta * t),
    y = expression(R^2)
  ),
    corplot3 + 
        theme(legend.position="none") + 
        labs(x="wastewater", y="clinical"),
    ncol=1,
    labels=LETTERS[2:3], label_size=20
)
# line_plot_leg <- cowplot::get_legend(line_plot)
comp_plt1 <- plot_grid(
    line_plot + theme(legend.position="none"),
    corplots,
    rel_widths=c(2.5,1),
    labels=LETTERS[1], label_size=20
)

full_plot1b <- plot_grid(comp_plt1, line_plot_leg, ncol=1, rel_heights=c(5,1))
full_plot1b
#         line_plot


# +
options(repr.plot.width=14, repr.plot.height=12)

corplots <- plot_grid(
    ccf_plot + 
        theme(legend.position="none"),
    corplot1 + 
        theme(legend.position="none") +
        labs(x="LS", y="clinical"),
    corplot2 + 
        theme(legend.position="none") + 
        labs(x="SL1", y="clinical"),
    nrow=1,
    labels=LETTERS[2:4], label_size=20
)
line_plot_leg <- cowplot::get_legend(line_plot)
comp_plt1 <- plot_grid(
    line_plot + theme(legend.position="none"),
    corplots,
    nrow=2,
    rel_heights=c(2,1),
    labels=LETTERS[1], label_size=20
)

full_plot2 <- plot_grid(comp_plt1, line_plot_leg, ncol=1, rel_heights=c(8,1))
full_plot2
#         line_plot


# +
options(repr.plot.width=5, repr.plot.height=5)

subfig1 <- png::readPNG("plots/subfig2.png")
subfig1grob <- grid::rasterGrob(subfig1)

plot_grid(subfig1grob)

# +
options(repr.plot.width=5, repr.plot.height=5)

plt_dumdec1 <- ggplot() +
 geom_bar(aes(x=paste("b",1:3, sep=""), y=c(0.7, 0.25, 0.05)), stat="identity", fill=c("#95a8d8", "#f9db78", "#b1d095")) +
 geom_errorbar(aes(x=1:3, ymin=c(0.6, 0.15, 0), ymax=c(0.75, 0.35, 0.1)),
               stat="identity", width=0.25) +
labs(x="", y="rel. abundance")+
ylim(c(0,1)) + 
    theme_classic(base_size = 18)

plt_dumdec1

# +
options(repr.plot.width=7, repr.plot.height=5)


times <- 1:20
abund1 <- boot::inv.logit(0.2*(times-8))
abund2 <- 1-abund1
abund3 <- boot::inv.logit(-0.2*(times+8))
abund <- data.frame(V1=abund1, V2=abund2, V3=abund3)
abund <- abund/rowSums(abund)

mycolors <- c("#95a8d8", "#f9db78", "#b1d095")
plt_dumdec2 <- ggplot() +
    geom_line(aes(x=times, y=abund$V1), color=mycolors[1], size=2) +
    geom_line(aes(x=times, y=abund$V2), color=mycolors[2], size=2) +
    geom_line(aes(x=times, y=abund$V3), color=mycolors[3], size=2) +
    geom_ribbon(aes(x=times,
                    ymin=pmax(abund$V1-0.8*(abund$V1-0.5)^2-0.1,0),
                    ymax=pmin(abund$V1+0.8*(abund$V1-0.5)^2+0.1,1)),
                fill=mycolors[1], alpha=0.4) +
    geom_ribbon(aes(x=times,
                    ymin=pmax(abund$V2-0.8*(abund$V2-0.5)^2-0.1,0),
                    ymax=pmin(abund$V2+0.8*(abund$V2-0.5)^2+0.1,1)),
                fill=mycolors[2], alpha=0.4)+
    geom_ribbon(aes(x=times,
                    ymin=pmax(abund$V3-0.2*(abund$V3-0.5)^2-0.1,0),
                    ymax=pmin(abund$V3+0.15*(abund$V3-0.5)^2+0.1,1)),
                fill=mycolors[3], alpha=0.4) +
#     labs(x="time", y="rel. abundance") +
    labs(x="time", y="") +
    theme_classic(base_size = 18) +
    theme(axis.text.y=element_blank(),
      axis.ticks.y=element_blank())    


plt_dumdec2

# +
options(repr.plot.width=14, repr.plot.height=4)

examp_plot <- plot_grid(subfig1grob, plt_dumdec2, nrow=1, rel_widths = c(3,2))
examp_plot <- plot_grid(subfig1grob, plt_dumdec1, plt_dumdec2, nrow=1, rel_widths = c(3,1.2,2))

examp_plot

# +
options(repr.plot.width=14, repr.plot.height=16)

corplots <- plot_grid(
    ccf_plot + 
        theme(legend.position="none"),
    corplot1 + 
        theme(legend.position="none") +
        labs(x="LS", y="clinical"),
    corplot2 + 
        theme(legend.position="none") + 
        labs(x="SL1", y="clinical"),
    nrow=1,
    labels=LETTERS[3:5], label_size=20
)
line_plot_leg <- cowplot::get_legend(line_plot)
comp_plt1 <- plot_grid(
    line_plot + theme(legend.position="none"),
    corplots,
    nrow=2,
    rel_heights=c(2,1),
    labels=LETTERS[2], label_size=20
)

full_plot2 <- plot_grid(comp_plt1, line_plot_leg, ncol=1, rel_heights=c(8,1))
full_plot3 <- plot_grid(examp_plot, full_plot2, ncol=1, rel_heights=c(2,8), labels=LETTERS[1], label_size=20)
full_plot3
ggsave("plots/full_plot3.pdf", full_plot3, width = 14, height = 16)
#         line_plot

# -

# # Coverage plots

# +
wwtp_names <- c("ARA Altenrhein", "ARA Chur", "STEP Vidy", "ARA Sensetal", "CDA Lugano", "ARA Werdhölzli")
filenames <- c("processed_normed_data_altenrhein_v1.csv", "processed_normed_data_chur_v1.csv", "processed_normed_data_lausanne.csv", "processed_normed_data_laupen_v1.csv", "processed_normed_data_lugano_v1.csv", "processed_normed_data_zurich_v1.csv")

case_dfs <- lapply(1:6, function(i){
  t_df <- read.csv(paste("data/CaseNumbers/", filenames[i], sep = ""), sep=";")
  t_df$wwtp <- wwtp_names[i]
  t_df
})
case_df <- Reduce(function(...) rbind.data.frame(...), case_dfs)
case_df$date <- as.Date(case_df$X)

case_df_short <- case_df %>% 
  filter(date >= min(robust_deconv_df_flat$index), 
                   date <= max(robust_deconv_df_flat$index))
                  
case_df_short$location <- stringi::stri_replace_all_fixed(case_df_short$wwtp,
                                c("ARA Sensetal", "CDA Lugano", "STEP Vidy",  "ARA Werdhölzli", "ARA Chur", "ARA Altenrhein"),
                                c('Laupen (BE)', 'Lugano (TI)', 'Lausanne (VD)',  'Zürich (ZH)', 'Chur (GR)', 'Altenrhein (SG)'),
                                vectorize_all = F)


pltcase <- ggplot(data=case_df_short) + 
  geom_line(aes(x=date,
                y=median_7d_new_cases..1..d.100000.capita..,
                color="clinical")) +
  geom_line(aes(x=date,
                y=median_7d_sars_cov2_rna..gc..d.100000.capita.. / 1.75e+11,
                color="wastewater")) +
  geom_point(aes(x=date,
                y=new_cases..1..d.100000.capita..,
                color="clinical"), 
             size=1, shape=1) +
  geom_point(aes(x=date,
                y=sars_cov2_rna..gc..d.100000.capita.. / 1.75e+11 ,
                color="wastewater"),
            size=1, shape=1) +
  facet_wrap(~location, ncol=1, strip.position = "left") +
  scale_y_continuous(
    name = "Covid-19 incidence per day / 100'000 people",
        sec.axis = sec_axis(~.*1.75e+11/ 1E13, name="genome copies per day per 100'000 people (*10^13)")
  ) + 
  theme_bw() + 
  theme(legend.position = "bottom") + 
  labs(colour="")
                  
pltcase

# +
# ggplot(data=dat_cov_merged) + 
#     geom_tile(aes(x=date, y=as.numeric(amplicon), fill=(value))) +
#     facet_wrap(~location, ncol=1, strip.position = "left") +
#     theme_bw() + 
#     theme(legend.position="bottom") + 
#     labs(fill="log10 read depth", y="amplicon") 

# +
dat_cov <- read.csv("data/amplicons_coverages.csv")
dat_cov_long <- reshape2::melt(dat_cov)
dat_cov_long$amplicon <- gsub("X", "", dat_cov_long$variable)
# dat_cov_long
timeline <- read.table("data/timeline.tsv", sep="\t", header=TRUE)
# timeline
dat_cov_merged <- merge(dat_cov_long, timeline, on="sample", how="inner")
# dat_cov_merged
dat_cov_merged$date <- as.Date(dat_cov_merged$date)


dat_cov_merged <- dat_cov_merged %>% 
  filter(date >= min(robust_deconv_df_flat$index), 
                   date <= max(robust_deconv_df_flat$index)) %>%
  filter(location %in% c('Lugano (TI)','Zürich (ZH)','Lausanne (VD)','Chur (GR)','Altenrhein (SG)','Laupen (BE)'))

pltcov <- ggplot(data=dat_cov_merged) + 
    geom_tile(aes(x=date, y=as.numeric(amplicon), fill=log10(value))) +
    facet_wrap(~location, ncol=1, strip.position = "left") +
    theme_bw() + 
    theme(legend.position="bottom") + 
    labs(fill="log10 read depth", y="amplicon") 

pltcov

# +
library(lubridate)  


dat_cov_count <- aggregate(value ~ date + location, dat_cov_merged, FUN=function(x){mean(x > 100)})
dat_cov_count$month <- floor_date(dat_cov_count$date, "month")

boxplot_per_month <- ggplot(data = dat_cov_count) + 
  geom_boxplot(aes(x = factor(month), y = value, fill = location)) +
#   facet_wrap(~location, ncol = 3, strip.position = "top") +
  theme_bw() +
  labs(x = "Month", y = "Amplicons Covered", fill = "Location") +
  scale_x_discrete(labels = month.name) +  
  scale_y_continuous(labels = scales::percent_format(scale = 100)) +  # 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))  

print(boxplot_per_month)
# -

pltcase + pltcov + plot_annotation(tag_levels = list(c("A", "B")))
ggsave("plots/cov_plots.pdf", width = 14, height = 14)

unique(case_df_short$wwtp)

dat_cov_count <- aggregate(value ~ date + location, dat_cov_merged, FUN=function(x){mean(x >= 10)})
case_df_short$location <- stringi::stri_replace_all_fixed(case_df_short$wwtp,
                                c("ARA Sensetal", "CDA Lugano", "STEP Aire",  "ARA Werdhölzli", "ARA Chur", "ARA Altenrhein"),
                                c('Laupen (BE)', 'Lugano (TI)', 'Lausanne (VD)',  'Zürich (ZH)', 'Chur (GR)', 'Altenrhein (SG)'),
                                vectorize_all = F)
dat_cov_count2 <- merge(dat_cov_count, case_df_short, on=list("date", "location"), how="inner")
pltcov2 <- ggplot(data=dat_cov_count2) + 
    geom_line(aes(x=date, y=value,
                 color="genome coverage")) +
    geom_line(aes(x=date,
                  y=median_7d_sars_cov2_rna..gc..d.100000.capita.. / max(dat_cov_count2$median_7d_sars_cov2_rna..gc..d.100000.capita.., na.rm = TRUE),
                 color="wastewater loads")) +
    facet_wrap(~location, ncol=3, strip.position = "top") +
    theme_bw() + 
    theme(legend.position="bottom")
pltcov2



# +
pltcov2 <- ggplot(data=dat_cov_count) + 
    geom_line(aes(x=date, y=value,)) +
    facet_wrap(~location, ncol=3, strip.position = "top") +
    theme_bw() + 
    theme(legend.position="bottom")
pltcov2


pltcase <- ggplot(data=case_df_short) + 
  geom_line(aes(x=date,
                y=median_7d_new_cases..1..d.100000.capita..,
                color="clinical")) +
  geom_line(aes(x=date,
                y=median_7d_sars_cov2_rna..gc..d.100000.capita.. / 1.75e+11,
                color="wastewater")) +
  geom_point(aes(x=date,
                y=new_cases..1..d.100000.capita..,
                color="clinical"), 
             size=1, shape=1) +
  geom_point(aes(x=date,
                y=sars_cov2_rna..gc..d.100000.capita.. / 1.75e+11 ,
                color="wastewater"),
            size=1, shape=1) +
  facet_wrap(~wwtp, ncol=1, strip.position = "left") +
  scale_y_continuous(
    name = "Covid-19 incidence per day / 100'000 people",
        sec.axis = sec_axis(~.*1.75e+11/ 1E13, name="genome copies per day per 100'000 people (*10^13)")
  ) + 
  theme_bw() + 
  theme(legend.position = "bottom")
                  
pltcase
# -

# # Composite plots

# +
options(repr.plot.width=13, repr.plot.height=15)


(plot_grid(fig1agrob)  / line_plot_fin / (ccf_plot_fin  | boxplot_per_month)) +
  plot_layout(heights = c(2.3, 1,1), widths=c(2,1)) +
  plot_annotation(tag_levels = list(c("A", "B", "C", "D", "E")))
# boxplot_per_month

# (line_plot_fin | (ccf_plot_fin / corplot3_fin)) +
#   plot_layout(widths = c(3, 1), heights = c(1, 1, 1)) +
#   plot_annotation(tag_levels = list(c("B", "C", "D")))

# +
tallymut <- read.table("data/tallymut_line.tsv", sep="\t", header=TRUE)
# head(tallymut)

# colnames(tallymut)

var_short <- c('al','be','de','ka','ga')




# +
# Filter and deduplicate
tallymut_filtered <- tallymut %>%
  filter(al != "" | be != "" | de != "" | ka != "" | ga != "") %>%  # Filter rows where specified columns are not empty
  distinct(pos, .keep_all = TRUE)

dim(tallymut_filtered[,var_short])
# -

length(unique(robust_deconv_df_flat$index))
