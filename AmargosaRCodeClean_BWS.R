library(vegan)
library(tidyverse)
library(sf)
library(indicspecies)
library(car)

dat <- read.csv("AmargosaDataCompiled.csv", stringsAsFactors = FALSE)
surface_dat <- dat %>%
  filter(
    Depthname == "surface",
    !is.na(Biomass.gm2)
  )

veg <- surface_dat %>%
  select(12:28)   # L = 12, AB = 28

veg <- as.data.frame(veg)
rownames(veg) <- surface_dat$ID

env <- surface_dat %>%
  select(3:10, WetlandCategory)

env <- as.data.frame(env)
rownames(env) <- surface_dat$ID

all(rownames(veg) == rownames(env))

env$ID <- rownames(env)
env$Location <- sub("^([A-Z]+).*", "\\1", env$ID)
table(env$Location)
env$Location <- factor(env$Location)
env$Location[env$Location == "PKA"] <- "PK"
env$Location[env$Location == "PKB"] <- "PK"
env$Location <- factor(env$Location)

env$WetlandCategory <- factor(env$WetlandCategory)

loc_cols <- c("ATWS" = "#1b9e77",
              "PK"   = "#d95f02",
              "TOR"  = "#7570b3",
              "CACT" = "#e7298a")


nmds <- metaMDS(veg, distance = "bray", k = 2, trymax = 100)
adonis2(veg ~ PercC * Biomass.gm2, data = env, method = "bray")
# Permutation test for adonis under reduced model
# Permutation: free
# Number of permutations: 999
# 
# adonis2(formula = veg ~ PercC * Biomass.gm2, data = env, method = "bray")
#           Df SumOfSqs      R2      F Pr(>F)    
# Model     3   3.1489 0.29142 3.9757  0.001 ***
# Residual 29   7.6563 0.70858                  
# Total    32  10.8052 1.00000                  
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

plot(nmds, type = "n")
points(nmds,
       display = "sites",
       pch = 21,
       bg  = loc_cols[env$Location],
       cex = 1.3)

ef <- envfit(nmds, env[, c("PercC", "PercN", "Cstock_kg.m2", "CNRatio", "Biomass.gm2")], permutations = 999)
plot(ef, col = "black")

legend("topright",
       legend = levels(env$Location),
       pt.bg  = loc_cols[levels(env$Location)],
       pch    = 21,
       bty    = "n",
       title  = "Location")


#### Final NMDS figure code, consistent with Frontiers guidelines: 

cairo_pdf("Sullivan_NMDS_Final.pdf",
          width = 3.5,
          height = 3.5,
          family = "Helvetica")

par(mar = c(3.2, 3.2, 1, 1),   # smaller margins
    las = 1,
    cex.axis = 0.8,           # smaller axis numbers
    cex.lab  = 0.9,           # smaller axis labels
    tcl = -0.3,
    family = "Helvetica")


# Clean vector labels
vec_labels <- c(
  PercC        = "%C",
  PercN        = "%N",
  Cstock_kg.m2 = "C stock",
  CNRatio      = "C:N",
  Biomass.gm2  = "Biomass"
)

# Keep only significant vectors
ef_vec <- scores(ef, display = "vectors")
ef_p   <- ef$vectors$pvals

sig_vec <- ef_vec[ef_p <= 0.05, , drop = FALSE]

# Start empty NMDS plot
plot(nmds, type = "n")

mtext("NMDS axis 1", side = 1, line = 2.2, cex = 0.9)
mtext("NMDS axis 2", side = 2, line = 2.2, cex = 0.9, las = 0)

# Add points
points(nmds,
       display = "sites",
       pch = 21,
       bg  = loc_cols[env$Location],
       col = "black",
       cex = 0.8)              # smaller points

# Scale arrows nicely
mult <- vegan:::ordiArrowMul(sig_vec)

# Draw arrows
arrows(0, 0,
       sig_vec[,1] * mult,
       sig_vec[,2] * mult,
       length = 0.06,
       lwd = 1,
       col = "black")


# ---- OPTION 1 INSERTED HERE ----

# Base label coordinates
xpos <- sig_vec[,1] * mult * 1.08
ypos <- sig_vec[,2] * mult * 1.08

# Nudge %C upward slightly
if ("PercC" %in% rownames(sig_vec)) {
  ypos[rownames(sig_vec) == "PercC"] <-
    ypos[rownames(sig_vec) == "PercC"] - 0.1
}

# Nudge %N downward slightly
if ("PercN" %in% rownames(sig_vec)) {
  ypos[rownames(sig_vec) == "PercN"] <-
    ypos[rownames(sig_vec) == "PercN"] + 0.1
}

# Add vector labels
text(xpos,
     ypos,
     labels = vec_labels[rownames(sig_vec)],
     cex = 0.8)                # smaller vector labels


# Legend
legend("topright",
       legend = names(loc_cols),
       pt.bg  = loc_cols,
       pch    = 21,
       pt.cex = 0.9,
       cex    = 0.8,
       bty    = "n")

dev.off()





#### End plotting of the NMDS

#CLustering analysis - not included in manuscript

veg_dist <- vegdist(veg, method = "bray")
clust <- hclust(veg_dist, method = "average")
plot(clust)
env$VegCluster <- factor(cutree(clust, k = 4))

plot(clust, labels = rownames(veg), main = "Vegetation Clustering (Bray–Curtis)")
rect.hclust(clust, k = 4, border = 2:4)


plot(nmds, type = "n")
points(nmds,
       display = "sites",
       pch = 21,
       bg = env$VegCluster,
       cex = 1.3)

ordihull(nmds,
         groups = env$VegCluster,
         draw = "polygon",
         col = 1:4,
         label = TRUE)

adonis2(veg ~ VegCluster,
        data = env,
        method = "bray",
        permutations = 999)
# 
# Permutation test for adonis under reduced model
# Permutation: free
# Number of permutations: 999
# 
# adonis2(formula = veg ~ VegCluster, data = env, permutations = 999, method = "bray")
#           Df SumOfSqs      R2      F Pr(>F)    
# Model     3   6.8049 0.59069 14.913  0.001 ***
# Residual 31   4.7153 0.40931                  
# Total    34  11.5203 1.00000                  
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1


## Indicator species

ind <- multipatt(veg,
                 env$VegCluster,
                 func = "IndVal.g",
                 control = how(nperm = 999))

summary(ind, indvalcomp = TRUE)



scores <- scores(nmds, display = "sites")
env$NMDS1 <- scores[,1]
env$NMDS2 <- scores[,2]

mod <- lm(PercC ~ NMDS1 + NMDS2, data = env) 
summary(mod)

plot(env$NMDS1, env$PercC,
     pch = 21,
     bg = "grey",
     xlab = "NMDS Axis 1 (Vegetation composition)",
     ylab = "% Soil C")

abline(lm(PercC ~ NMDS1, data = env), lwd = 2)



crPlots(mod, terms = "NMDS1")

plot(env$NMDS1, env$PercC,
     pch = 21,
     bg = env$VegCluster2,
     xlab = "NMDS Axis 1",
     ylab = "% Soil C")

ggplot(env, aes(x = NMDS1, y = PercC)) +
  geom_point(size = 3) +
  geom_smooth(method = "lm", se = TRUE) +
  theme_classic() +
  labs(x = "NMDS Axis 1 (Vegetation composition)",
       y = "% Soil C")

### Relating NMDS Axis 1 to Soil C

wet_cols <- c(
  "A" = "#0072B2",  # blue
  "B" = "#D55E00",  # vermillion
  "C" = "#009E73"   # bluish green
)

loc_shapes <- c(
  "ATWS" = 21,
  "PK"   = 22,
  "TOR"  = 24,
  "CACT" = 25
)

cairo_pdf("Sullivan_NMDS1toSoilC_Final.pdf",
          width = 3.5,
          height = 3.5,
          family = "Helvetica")

ggplot(env, aes(x = NMDS1, y = PercC)) +
  
  # ---- Layer 1: color (WetlandCategory) ----
geom_point(aes(fill = WetlandCategory),
           shape = 21,
           size = 2.5,
           stroke = 0.6,
           colour = "black") +
  
  # ---- Layer 2: shape (Location) ----
geom_point(aes(shape = Location),
           size = 2.5,
           stroke = 0.6,
           colour = "black",
           fill = NA) +
  
  # ---- Nonlinear curve ----
stat_smooth(
  aes(group = 1),
  method = "nls",
  formula = y ~ a * exp(b * x),
  method.args = list(start = list(a = max(env$PercC), b = -0.5)),
  se = FALSE,
  linewidth = 0.8,
  color = "black",
  show.legend = FALSE
) +
  
  scale_fill_manual(values = wet_cols,
                    name = "Wetland category") +
  
  scale_shape_manual(values = loc_shapes,
                     name = "Location") +
  
  theme_classic(base_family = "Helvetica") +
  
  labs(x = "NMDS axis 1",
       y = "Soil C (%)") +
  
  theme(
    axis.title = element_text(size = 9),
    axis.text  = element_text(size = 8),
    legend.title = element_text(size = 8),
    legend.text  = element_text(size = 7),
    
    # ---- Embed legend inside plot ----
    legend.position = c(0.75, 0.75),   # move inside panel
    legend.background = element_blank(),
    legend.key.size = unit(0.3, "cm")
  )

dev.off()


#### Stats for NMDS Axis 1 to Soil C comparison


exp_mod <- nls(
  PercC ~ a * exp(b * NMDS1),
  data = env,
  start = list(a = max(env$PercC), b = -0.5)
)
coef(exp_mod)
#          a          b 
#  5.4509984 -0.8980316 
summary(exp_mod)
# Formula: PercC ~ a * exp(b * NMDS1)
# 
# Parameters:
#   Estimate Std. Error t value Pr(>|t|)    
# a   5.4510     1.1188   4.872 3.10e-05 ***
# b  -0.8980     0.1422  -6.315 5.02e-07 ***
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# 
# Residual standard error: 5.605 on 31 degrees of freedom
# 
# Number of iterations to convergence: 7 
# Achieved convergence tolerance: 2.597e-06

null_mod <- nls(
  PercC ~ a,
  data = env,
  start = list(a = mean(env$PercC))
)
anova(null_mod, exp_mod)
# Analysis of Variance Table
# 
# Model 1: PercC ~ a
# Model 2: PercC ~ a * exp(b * NMDS1)
#   Res.Df Res.Sum Sq Df Sum Sq F value   Pr(>F)    
# 1     32    2658.80                               
# 2     31     973.96  1 1684.8  53.627 3.05e-08 ***
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1


### Aboveground biomass to soil C


surface_dat$lnBiom<-log(surface_dat$Biomass.gm2)


### Final version of biomass to C 

env$lnBiom<-log(env$Biomass.gm2)


cairo_pdf("Sullivan_BiomassToSoilC_Final.pdf",
          width = 3.5,
          height = 3.5,
          family = "Helvetica")

ggplot(env, aes(x = lnBiom, y = PercC)) +
  
  # ---- Layer 1: fill (WetlandCategory) ----
geom_point(aes(fill = WetlandCategory),
           shape = 21,
           size = 2.5,
           stroke = 0.6,
           colour = "black") +
  
  # ---- Layer 2: shape (Location) ----
geom_point(aes(shape = Location),
           size = 2.5,
           stroke = 0.6,
           colour = "black",
           fill = NA) +
  
  # ---- Exponential curve (single fit) ----
stat_smooth(
  aes(group = 1),
  method = "nls",
  formula = y ~ a * exp(b * x),
  method.args = list(
    start = list(
      a = min(env$PercC),
      b = 0.5
    )
  ),
  se = FALSE,
  linewidth = 0.8,
  color = "black",
  show.legend = FALSE
) +
  
  scale_fill_manual(values = wet_cols,
                    name = "Wetland category") +
  
  scale_shape_manual(values = loc_shapes,
                     name = "Location") +
  
  theme_classic(base_family = "Helvetica") +
  
  labs(
    x = expression(ln~biomass~(g~m^{-2})),
    y = "Soil C (%)"
  ) +
  
  theme(
    axis.title = element_text(size = 9),
    axis.text  = element_text(size = 8),
    legend.title = element_text(size = 8),
    legend.text  = element_text(size = 7),
    legend.position = c(0.25, 0.75),  # embedded legend
    legend.background = element_blank(),
    legend.key.size = unit(0.3, "cm")
  )

dev.off()

#### Stats relating aboveground biomass to soil C
exp_mod_biom <- nls(
  PercC ~ a * exp(b * lnBiom),
  data = surface_dat,
  start = list(
    a = min(surface_dat$PercC),
    b = 0.5
  )
)

summary(exp_mod_biom)
# Formula: PercC ~ a * exp(b * lnBiom)
# 
# Parameters:
#   Estimate Std. Error t value Pr(>|t|)   
# a   0.4586     0.4599   0.997  0.32641   
# b   0.4328     0.1293   3.348  0.00215 **
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# 
# Residual standard error: 7.326 on 31 degrees of freedom
# 
# Number of iterations to convergence: 7 
# Achieved convergence tolerance: 1.686e-06
null_mod_biom <- nls(
  PercC ~ a,
  data = surface_dat,
  start = list(a = mean(surface_dat$PercC))
)

anova(null_mod_biom, exp_mod_biom)
# Analysis of Variance Table
# 
# Model 1: PercC ~ a
# Model 2: PercC ~ a * exp(b * lnBiom)
#   Res.Df Res.Sum Sq Df Sum Sq F value    Pr(>F)    
# 1     32     2658.8                                
# 2     31     1663.8  1 995.03   18.54 0.0001551 ***
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

#### Bareground to soil C
#### Final version of bare ground to PercC
surface_dat$Location<-env$Location

cairo_pdf("Sullivan_BareGroundToSoilC_Final.pdf",
          width = 3.5,
          height = 3.5,
          family = "Helvetica")

ggplot(surface_dat, aes(x = BareGround, y = PercC)) +
  
  # ---- Layer 1: fill (WetlandCategory) ----
geom_point(aes(fill = WetlandCategory),
           shape = 21,
           size = 2.5,
           stroke = 0.6,
           colour = "black") +
  
  # ---- Layer 2: shape (Location) ----
geom_point(aes(shape = Location),
           size = 2.5,
           stroke = 0.6,
           colour = "black",
           fill = NA) +
  
  # ---- Exponential curve (single fit) ----
stat_smooth(
  aes(group = 1),
  method = "nls",
  formula = y ~ a * exp(b * x),
  method.args = list(
    start = list(
      a = max(env$PercC),
      b = -0.02
    )
  ),
  se = FALSE,
  linewidth = 0.8,
  color = "black",
  show.legend = FALSE
) +
  
  scale_fill_manual(values = wet_cols,
                    name = "Wetland category") +
  
  scale_shape_manual(values = loc_shapes,
                     name = "Location") +
  
  theme_classic(base_family = "Helvetica") +
  
  labs(
    x = "Bare ground (%)",
    y = "Soil C (%)"
  ) +
  
  theme(
    axis.title = element_text(size = 9),
    axis.text  = element_text(size = 8),
    legend.title = element_text(size = 8),
    legend.text  = element_text(size = 7),
    legend.position = c(0.75, 0.75),  # embedded legend
    legend.background = element_blank(),
    legend.key.size = unit(0.3, "cm")
  )

dev.off()

###### Stats - bareground to soil C

exp_bg_mod <- nls(
  PercC ~ a * exp(b * BareGround),
  data = surface_dat,
  start = list(
    a = max(env$PercC),
    b = -0.02
  )
)
coef(exp_bg_mod)
#           a           b 
# 11.31368141 -0.08340874 
summary(exp_bg_mod)
# 
# Formula: PercC ~ a * exp(b * BareGround)
# Parameters:
#   Estimate Std. Error t value Pr(>|t|)    
# a 11.31368    1.81741   6.225 6.48e-07 ***
# b -0.08341    0.07671  -1.087    0.285    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# 
# Residual standard error: 7.959 on 31 degrees of freedom
# 
# Number of iterations to convergence: 9 
# Achieved convergence tolerance: 5.829e-06

# beta coefficient not significant! 


null_bg_mod <- nls(
  PercC ~ a,
  data = surface_dat,
  start = list(a = mean(env$PercC))
)

anova(null_bg_mod, exp_bg_mod)
# Analysis of Variance Table
# 
# Model 1: PercC ~ a
# Model 2: PercC ~ a * exp(b * BareGround)
#   Res.Df Res.Sum Sq Df Sum Sq F value   Pr(>F)   
# 1     32     2658.8                              
# 2     31     1963.7  1 695.15  10.974 0.002357 **
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Different than a straight line though. 


##### Test of perc c difference among sites (not used in manuscript)

mod_percC <- aov(PercC ~ Location, data = env)
summary(mod_percC)
#             Df Sum Sq Mean Sq F value Pr(>F)  
# Location     3  728.5  242.84   3.648  0.024 *
# Residuals   29 1930.3   66.56                 
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

TukeyHSD(mod_percC)

bartlett.test(PercC ~ Location, data = env)
# heteroscedastic. ANOVA violates assumption

ggplot(env, aes(x = Location, y = PercC)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.7) +
  theme_classic() +
  labs(x = "Location",
       y = "% Soil C") +
  theme(
    axis.title = element_text(size = 14),
    axis.text  = element_text(size = 12)
  )

#########################
# Functional plant groups
#########################

surface_dat$facobl<-surface_dat$Facultative+surface_dat$Obligate

### Final facobl to PercC 
cairo_pdf("Sullivan_FacObltoPercC_Final.pdf",
          width = 3.5,
          height = 3.5,
          family = "Helvetica")

ggplot(surface_dat, aes(x = facobl, y = PercC)) +
  
  # ---- Layer 1: fill (WetlandCategory) ----
geom_point(aes(fill = WetlandCategory),
           shape = 21,
           size = 2.5,
           stroke = 0.6,
           colour = "black") +
  
  # ---- Layer 2: shape (Location) ----
geom_point(aes(shape = Location),
           size = 2.5,
           stroke = 0.6,
           colour = "black",
           fill = NA) +
  
  # ---- Exponential curve (single fit) ----
stat_smooth(
  aes(group = 1),
  method = "nls",
  formula = y ~ a * exp(b * x),
  method.args = list(
    start = list(
      a = min(surface_dat$PercC),
      b = 0.02
    )
  ),
  se = FALSE,
  linewidth = 0.8,
  color = "black",
  show.legend = FALSE
) +
  
  scale_fill_manual(values = wet_cols,
                    name = "Wetland category") +
  
  scale_shape_manual(values = loc_shapes,
                     name = "Location") +
  
  theme_classic(base_family = "Helvetica") +
  
  labs(
    x = "Facultative & obligate cover (%)",
    y = "Soil C (%)"
  ) +
  
  theme(
    axis.title = element_text(size = 9),
    axis.text  = element_text(size = 8),
    legend.title = element_text(size = 8),
    legend.text  = element_text(size = 7),
    legend.position = c(0.25, 0.75),  # embedded legend
    legend.background = element_blank(),
    legend.key.size = unit(0.3, "cm")
  )

dev.off()
##############

# Stats for facultative and obligate wetland status to soil C

exp_mod_facobl <- nls(
  PercC ~ a * exp(b * facobl),
  data = surface_dat,
  start = list(
    a = min(surface_dat$PercC),
    b = 0.02
  )
)

summary(exp_mod_facobl)
# Nothing significant
null_mod_facobl <- nls(
  PercC ~ a,
  data = surface_dat,
  start = list(a = mean(surface_dat$PercC))
)

anova(null_mod_facobl, exp_mod_facobl)
# Analysis of Variance Table
# 
# Model 1: PercC ~ a
# Model 2: PercC ~ a * exp(b * facobl)
#   Res.Df Res.Sum Sq Df Sum Sq F value    Pr(>F)    
# 1     32     2658.8                                
# 2     31     1846.5  1 812.33  13.638 0.0008506 ***
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1







### Ordinate based on functional group:
func <- surface_dat %>%
  select(Upland, Facultative, Obligate)

rownames(func) <- surface_dat$ID

nmds_func <- metaMDS(func, distance = "bray", k = 2)

func_pca <- rda(func, scale = TRUE)
plot(func_pca, type = "n")
points(func_pca, display = "sites")

adonis2(func ~ Location, data = surface_dat, method = "bray")


###### Extract GPS coords: 

st_layers("2025-Amargosa.GPX")
wps <- st_read("2025-Amargosa.GPX", layer = "waypoints")

coords <- st_coordinates(wps)

waypoints_df <- cbind(
  st_drop_geometry(wps),
  longitude = coords[,1],
  latitude  = coords[,2]
)

head(waypoints_df)

latlong_export <- data.frame(
  name      = waypoints_df$name,
  ele       = waypoints_df$ele,
  latitude  = waypoints_df$latitude,
  longitude = waypoints_df$longitude
)

coords <- st_coordinates(wps)

latlong_export <- data.frame(
  name      = wps$name,
  ele       = wps$ele,
  latitude  = coords[,2],
  longitude = coords[,1]
)

latlong_export$ele[is.na(latlong_export$ele)] <- ""


write.csv(
  latlong_export,
  file = "waypoints_latlong_ele.csv",
  row.names = FALSE,
  na = ""
)
