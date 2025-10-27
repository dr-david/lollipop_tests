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

# # Analyse simulation results

# + vscode={"languageId": "r"}
library(ggplot2)
library(dplyr)

# + vscode={"languageId": "r"}
out_dataframe_1 <- read.csv("./workflows/output_2_variants/final_results.csv")
out_dataframe_1$index <- as.Date(out_dataframe_1$index)
head(out_dataframe_1)

# + vscode={"languageId": "r"}
# Compute correlation per group
correlation_df <- out_dataframe_1 %>%
  group_by(mval, bw) %>%
  summarise(cor = cor(estimate, ground, method="pearson", use="pairwise.complete.obs"))
out_dataframe_1 <- left_join(out_dataframe_1, correlation_df, by = c("mval", "bw"))

correlation_df2 <- out_dataframe_1 %>%
  group_by(mval, bw) %>%
  summarise(cor = cor(estimate2, ground, method="pearson", use="pairwise.complete.obs"))
colnames(correlation_df2)[3] <- "cor2"
out_dataframe_1 <- left_join(out_dataframe_1, correlation_df2, by = c("mval", "bw"))

# + vscode={"languageId": "r"}
head(out_dataframe_1)

# + vscode={"languageId": "r"}
options(repr.plot.width=18, repr.plot.height=10)

out_dataframe_1$mval2 <- round(out_dataframe_1$mval, 2) # Round to 2 decimal places
out_dataframe_1$bw2 <- round(out_dataframe_1$bw, 2)

ggplot(data=out_dataframe_1) + 
    geom_line(aes(x=index, y=ground, color=variant, linetype="groundtruth")) + 
    geom_line(aes(x=index, y=estimate, color=variant, linetype="estimate (robust)")) + 
    geom_line(aes(x=index, y=estimate2, color=variant, linetype="estimate (OLS)")) + 
    facet_grid(mval2 ~ bw2, labeller = label_parsed) +
    xlab("")+ 
    ylab("Relative Abundance") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), 
         legend.position = "bottom") 

ggsave("./plots/sim1_full.pdf", width = 14, height = 8)
ggsave("./plots/sim1_full.jpeg", width = 14, height = 8, dpi=600)

# + vscode={"languageId": "r"}
df <- out_dataframe_1
# Convert mval and bw to factors
df$mval <- as.factor(round(df$mval, 2))
df$bw <- as.factor(round(df$bw, 2))


# Find unique levels for mval and bw
unique_mval_levels <- levels(df$mval)
unique_bw_levels <- levels(df$bw)


# Subset data 
subset_df <- df[df$mval %in% unique_mval_levels[c(1,6, 9, 10)],]
subset_df <- subset_df[subset_df$bw %in% unique_bw_levels[c(1,2, 10)],]

subset_df$mval = paste0("missing rate = ", subset_df$mval) 
subset_df$bw = paste0("bw = ", subset_df$bw) 

options(repr.plot.width=18, repr.plot.height=10)

ggplot(data=subset_df) + 
    geom_line(aes(x=index, y=ground, color=variant, linetype="groundtruth")) + 
    geom_line(aes(x=index, y=estimate, color=variant, linetype="estimate (robust)")) + 
    geom_line(aes(x=index, y=estimate2, color=variant, linetype="estimate (OLS)")) + 
    geom_text(aes(x=as.Date("1970-02-01"), y=0.85,
                  label=paste0("robust R2 = ", sprintf("%.3f", cor^2)))) + 
    geom_text(aes(x=as.Date("1970-02-01"), y=0.75,
                  label=paste0("OLS R2 = ", sprintf("%.3f", cor2^2)))) + 
    facet_grid(bw ~ mval) +
    labs(x="date", y="rel. abundance") + 
    theme_bw() + 
    theme(legend.position = "bottom")

# ggsave("./simulations/plots/sim1.pdf", width = 10, height = 6)
# -

# # 5 variants simulations. 
# ## Vary missing value rate and kernel bandwidth

# + vscode={"languageId": "r"}
out_dataframe_2 <- read.csv("./workflows/output_5_variants/final_results.csv")

out_dataframe_2$index <- as.Date(out_dataframe_2$index)
head(out_dataframe_2)

# + vscode={"languageId": "r"}
# Compute correlation per group
correlation_df <- out_dataframe_2 %>%
  group_by(mval, bw) %>%
  summarise(cor = cor(estimate, ground, method="pearson", use="pairwise.complete.obs"))
out_dataframe_2 <- left_join(out_dataframe_2, correlation_df, by = c("mval", "bw"))

correlation_df2 <- out_dataframe_2 %>%
  group_by(mval, bw) %>%
  summarise(cor = cor(estimate2, ground, method="pearson", use="pairwise.complete.obs"))
colnames(correlation_df2)[3] <- "cor2"
out_dataframe_2 <- left_join(out_dataframe_2, correlation_df2, by = c("mval", "bw"))

# + vscode={"languageId": "r"}
options(repr.plot.width=18, repr.plot.height=10)

out_dataframe_2$mval2 <- round(out_dataframe_2$mval, 2) # Round to 2 decimal places
out_dataframe_2$bw2 <- round(out_dataframe_2$bw, 2)

ggplot(data=out_dataframe_2) + 
    geom_line(aes(x=index, y=ground, color=variant, linetype="groundtruth")) + 
    geom_line(aes(x=index, y=estimate, color=variant, linetype="estimate (robust)")) + 
    geom_line(aes(x=index, y=estimate2, color=variant, linetype="estimate (OLS)")) + 
    facet_grid(mval2 ~ bw2, labeller = label_parsed) +
    xlab("")+ 
    ylab("Relative Abundance") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), 
         legend.position = "bottom") 

ggsave("./plots/sim2_full.pdf", width = 14, height = 8)
ggsave("./plots/sim2_full.jpeg", width = 14, height = 8, dpi=600)

# + vscode={"languageId": "r"}
df <- out_dataframe_2
# Convert mval and bw to factors
df$mval <- as.factor(round(df$mval, 2))
df$bw <- as.factor(round(df$bw, 2))


# Find unique levels for mval and bw
unique_mval_levels <- levels(df$mval)
unique_bw_levels <- levels(df$bw)


# Subset data 
subset_df <- df[df$mval %in% unique_mval_levels[c(1,6, 9, 10)],]
subset_df <- subset_df[subset_df$bw %in% unique_bw_levels[c(1,2, 10)],]

subset_df$mval = paste0("missing rate = ", subset_df$mval) 
subset_df$bw = paste0("bw = ", subset_df$bw) 

options(repr.plot.width=18, repr.plot.height=10)

ggplot(data=subset_df) + 
    geom_line(aes(x=index, y=ground, color=variant, linetype="groundtruth")) + 
    geom_line(aes(x=index, y=estimate, color=variant, linetype="estimate (robust)")) + 
    geom_line(aes(x=index, y=estimate2, color=variant, linetype="estimate (OLS)")) + 
    geom_text(aes(x=as.Date("1970-02-01"), y=0.85,
                  label=paste0("robust R2 = ", sprintf("%.3f", cor^2)))) + 
    geom_text(aes(x=as.Date("1970-02-01"), y=0.75,
                  label=paste0("OLS R2 = ", sprintf("%.3f", cor2^2)))) + 
    facet_grid(bw ~ mval) +
    labs(x="date", y="rel. abundance") + 
    theme_bw() + 
    theme(legend.position = "bottom")

# ggsave("./simulations/plots/sim2.pdf", width = 10, height = 6)
# -

# # 5 weird variants simulations. 
# ## Vary missing value rate and kernel bandwidth

# + vscode={"languageId": "r"}
out_dataframe_3 <- read.csv("./workflows/output_artificial_variants/final_results.csv")
out_dataframe_3$index <- as.Date(out_dataframe_3$index)
head(out_dataframe_3)

# + vscode={"languageId": "r"}
# Compute correlation per group
correlation_df <- out_dataframe_3 %>%
  group_by(mval, bw) %>%
  summarise(cor = cor(estimate, ground, method="pearson", use="pairwise.complete.obs"))
out_dataframe_3 <- left_join(out_dataframe_3, correlation_df, by = c("mval", "bw"))

correlation_df2 <- out_dataframe_3 %>%
  group_by(mval, bw) %>%
  summarise(cor = cor(estimate2, ground, method="pearson", use="pairwise.complete.obs"))
colnames(correlation_df2)[3] <- "cor2"
out_dataframe_3 <- left_join(out_dataframe_3, correlation_df2, by = c("mval", "bw"))

# + vscode={"languageId": "r"}
options(repr.plot.width=18, repr.plot.height=10)

out_dataframe_3$mval2 <- round(out_dataframe_3$mval, 2) # Round to 2 decimal places
out_dataframe_3$bw2 <- round(out_dataframe_3$bw, 2)

ggplot(data=out_dataframe_3) + 
    geom_line(aes(x=index, y=ground, color=variant, linetype="groundtruth")) + 
    geom_line(aes(x=index, y=estimate, color=variant, linetype="estimate (robust)")) + 
    geom_line(aes(x=index, y=estimate2, color=variant, linetype="estimate (OLS)")) + 
    facet_grid(mval2 ~ bw2, labeller = label_parsed) +
    xlab("")+ 
    ylab("Relative Abundance") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), 
         legend.position = "bottom") 

ggsave("./plots/sim3_full.pdf", width = 14, height = 8)
ggsave("./plots/sim3_full.jpeg", width = 14, height = 8, dpi=600)

# + vscode={"languageId": "r"}
df <- out_dataframe_3
# Convert mval and bw to factors
df$mval <- as.factor(round(df$mval, 2))
df$bw <- as.factor(round(df$bw, 2))


# Find unique levels for mval and bw
unique_mval_levels <- levels(df$mval)
unique_bw_levels <- levels(df$bw)


# Subset data 
subset_df <- df[df$mval %in% unique_mval_levels[c(1,6, 9, 10)],]
subset_df <- subset_df[subset_df$bw %in% unique_bw_levels[c(1,2, 10)],]

subset_df$mval = paste0("missing rate = ", subset_df$mval) 
subset_df$bw = paste0("bw = ", subset_df$bw) 

options(repr.plot.width=18, repr.plot.height=10)

ggplot(data=subset_df) + 
    geom_line(aes(x=index, y=ground, color=variant, linetype="groundtruth")) + 
    geom_line(aes(x=index, y=estimate, color=variant, linetype="estimate (robust)")) + 
    geom_line(aes(x=index, y=estimate2, color=variant, linetype="estimate (OLS)")) + 
    geom_text(aes(x=as.Date("1970-02-01"), y=0.85,
                  label=paste0("robust R2 = ", sprintf("%.3f", cor^2)))) + 
    geom_text(aes(x=as.Date("1970-02-01"), y=0.75,
                  label=paste0("OLS R2 = ", sprintf("%.3f", cor2^2)))) + 
    facet_grid(bw ~ mval) +
    labs(x="date", y="rel. abundance") + 
    theme_bw() + 
    theme(legend.position = "bottom")

# ggsave("./simulations/plots/sim3.pdf", width = 10, height = 6)

# + vscode={"languageId": "r"}

# -

# # Full plots

# + vscode={"languageId": "r"}
rename_map <- c(de = "B.1.617.2", al = "B.1.1.7", 
               om2 = "BA.2", om5 = "BA.5", om275 = "BA.2.75", ombq11="BQ.1.1", omxbb="XBB")

facet_labels <- c("no regularization", "regularization")

plt_lst <- lapply(list(out_dataframe_1, out_dataframe_2, out_dataframe_3), function(df){
    # Convert mval and bw to factors
    df$mval <- as.factor(round(df$mval, 2))
    df$bw <- as.factor(round(df$bw, 2))
    
    # Find unique levels for mval and bw
    unique_mval_levels <- levels(df$mval)
    unique_bw_levels <- levels(df$bw)

    # Subset data 
    # subset_df <- df[df$mval %in% unique_mval_levels[c(1, 2, 4, 5)],]
    subset_df <- df
    subset_df <- subset_df[subset_df$bw %in% unique_bw_levels[c(1, 2)],]

    subset_df$mval = paste0("missing rate = ", subset_df$mval) 
    subset_df$bw = paste0("k = ", subset_df$bw) 
    
    subset_df <- subset_df %>%
      mutate(variant = ifelse(variant %in% names(rename_map), 
                              rename_map[variant], 
                              variant))

    options(repr.plot.width=18, repr.plot.height=10)

    plt <- ggplot(data=subset_df) + 
        geom_line(aes(x=index, y=ground, color=variant, linetype="groundtruth")) + 
        geom_line(aes(x=index, y=estimate, color=variant, linetype="SL1")) + 
        geom_line(aes(x=index, y=estimate2, color=variant, linetype="LS")) + 
        geom_text(aes(x=as.Date("1970-02-01"), y=0.85,
                      label=paste0("SL1 R2 = ", sprintf("%.3f", cor^2)))) + 
        geom_text(aes(x=as.Date("1970-02-01"), y=0.75,
                      label=paste0("LS R2 = ", sprintf("%.3f", cor2^2)))) + 
        facet_grid(mval ~ bw, labeller = labeller(bw = setNames(facet_labels, unique(subset_df$bw)))) +
        labs(x="", y="Relative Abundance", color=NULL, linetype=NULL) + 
        theme_bw(base_size = 14) + 
        theme(legend.position = "bottom", legend.box = "vertical",
             axis.text.x = element_text(angle = 45, hjust = 1),
               legend.spacing.y = unit(0.1, "cm"),
                legend.margin = margin(t = 0, b = 2, unit="pt")) +
        guides(
            color = guide_legend(order = 1, nrow = 1, byrow = TRUE), 
            linetype = guide_legend(order = 2, nrow = 1, byrow = TRUE)
        )
    return(plt)
})

# + vscode={"languageId": "r"}
cowplot::plot_grid(plotlist=plt_lst, ncol=3, labels = LETTERS)
ggsave("./plots/composite_plot_full.pdf", width = 14, height = 18)
ggsave("./plots/composite_plot_full.jpeg", width = 14, height = 18, dpi=600)

# + vscode={"languageId": "r"}



# + vscode={"languageId": "r"}
rename_map <- c(de = "B.1.617.2", al = "B.1.1.7", 
               om2 = "BA.2", om5 = "BA.5", om275 = "BA.2.75", ombq11="BQ.1.1", omxbb="XBB")

facet_labels <- c("no regularization", "regularization")

plt_lst <- lapply(list(out_dataframe_1, out_dataframe_2, out_dataframe_3), function(df){
    # Convert mval and bw to factors
    df$mval <- as.factor(round(df$mval, 2))
    df$bw <- as.factor(round(df$bw, 2))
    
    # Find unique levels for mval and bw
    unique_mval_levels <- levels(df$mval)
    unique_bw_levels <- levels(df$bw)

    # Subset data 
    subset_df <- df[df$mval %in% unique_mval_levels[c(1, 6, 10, 11)],]
    # subset_df <- df
    subset_df <- subset_df[subset_df$bw %in% unique_bw_levels[c(1, 2)],]

    subset_df$mval = paste0("missing rate = ", subset_df$mval) 
    subset_df$bw = paste0("k = ", subset_df$bw) 
    
    subset_df <- subset_df %>%
      mutate(variant = ifelse(variant %in% names(rename_map), 
                              rename_map[variant], 
                              variant))

    options(repr.plot.width=18, repr.plot.height=10)

    plt <- ggplot(data=subset_df) + 
        geom_line(aes(x=index, y=ground, color=variant, linetype="groundtruth")) + 
        geom_line(aes(x=index, y=estimate, color=variant, linetype="SL1")) + 
        geom_line(aes(x=index, y=estimate2, color=variant, linetype="LS")) + 
        geom_text(aes(x=as.Date("1970-02-01"), y=0.85,
                      label=paste0("SL1 R2 = ", sprintf("%.3f", cor^2)))) + 
        geom_text(aes(x=as.Date("1970-02-01"), y=0.75,
                      label=paste0("LS R2 = ", sprintf("%.3f", cor2^2)))) + 
        facet_grid(mval ~ bw, labeller = labeller(bw = setNames(facet_labels, unique(subset_df$bw)))) +
        labs(x="", y="Relative Abundance", color=NULL, linetype=NULL) + 
        theme_bw(base_size = 14) + 
        theme(legend.position = "bottom", legend.box = "vertical",
             axis.text.x = element_text(angle = 45, hjust = 1),
               legend.spacing.y = unit(0.1, "cm"),
                legend.margin = margin(t = 0, b = 2, unit="pt")) +
        guides(
            color = guide_legend(order = 1, nrow = 1, byrow = TRUE), 
            linetype = guide_legend(order = 2, nrow = 1, byrow = TRUE)
        )
    return(plt)
})

# + vscode={"languageId": "r"}
cowplot::plot_grid(plotlist=plt_lst, ncol=3, labels = LETTERS)
ggsave("./plots/composite_plot.pdf", width = 14, height = 8)
ggsave("./plots/composite_plot.jpeg", width = 14, height = 8, dpi=600)
