# Figures 1 and S1 of the article: reads the saved model outputs in out/, writes the figures to figures/.
#   Figure 1   figures/fig1_spec_curve_null_median.png   count under each covariance model against the twins
#   Figure S1  figures/figS1_ccfi_by_trait.png           CCFI by trait
# Run after 02_real_grid.R, 03_copula_null.R (per analysis), 04_ccfi.R, 05_ccfi_extract.R.
suppressMessages({library(ggplot2); library(dplyr)})
OUT <- Sys.getenv("FIG_OUT", "out"); FIG <- "figures"
dir.create(FIG, showWarnings = FALSE)
source(if (file.exists("R/fig_style.R")) "R/fig_style.R" else "fig_style.R")
ord  <- c("NEO120_domain","NEO120_facet","IPIP50_domain","HEXACO_domain","HEXACO_facet")
labs <- c(NEO120_domain="NEO-120, broad traits (5)", NEO120_facet="NEO-120, facets (30)",
          IPIP50_domain="IPIP-50, broad traits (5)", HEXACO_domain="HEXACO, broad traits (6)",
          HEXACO_facet="HEXACO, facets (24)")
fam  <- function(m) if (m %in% c("EII","VII")) "spherical" else
                    if (m %in% c("EEI","VEI","EVI","VVI")) "diagonal" else "ellipsoidal"

## ---- Figure 1: count under each covariance model vs the twins ----
rg <- readRDS(file.path(OUT, "real_grid_matched.rds"))
df <- do.call(rbind, lapply(ord, function(s){
  k <- rg[[s]]; data.frame(slice=s, k=as.integer(k), family=sapply(names(k), fam)) }))
df <- df %>% group_by(slice) %>% arrange(k, .by_group=TRUE) %>% mutate(x=row_number()) %>% ungroup()
band <- do.call(rbind, lapply(ord, function(s){
  r <- readRDS(file.path(OUT, paste0("nullmedian_", s, ".rds"))); q <- r$qmed
  data.frame(slice=s, lo=q[1], hi=q[3], realmed=r$real$median_k) }))
band$anno  <- paste0("Registered fit: ", outcome(band$realmed, band$lo, band$hi))
df$slice   <- factor(df$slice,   levels=ord, labels=labs[ord])
band$slice <- factor(band$slice, levels=ord, labels=labs[ord])
df$family  <- factor(df$family,  levels=c("spherical","diagonal","ellipsoidal"))
## Markers of Figure 1, drawn as the shape that each family of covariance models allows: a circle (spherical), an
## oval lying along the axis (diagonal), and a tilted oval (ellipsoidal). Sizes in millimetres.
mk <- function(x, y, kind) { t <- seq(0, 2 * pi, length.out = 49)
  sp <- switch(kind, sph = list(a = .95, b = .95, th = 0, fill = "black"), dia = list(a = 1.3, b = .78, th = 0, fill = "white"),
               ell = list(a = 1.3, b = .78, th = pi / 4, fill = "#BDBDBD"))
  dx <- sp$a * cos(t) * cos(sp$th) - sp$b * sin(t) * sin(sp$th); dy <- sp$a * cos(t) * sin(sp$th) + sp$b * sin(t) * cos(sp$th)
  grid::polygonGrob(grid::unit(x, "npc") + grid::unit(dx, "mm"), grid::unit(y, "npc") + grid::unit(dy, "mm"), gp = grid::gpar(fill = sp$fill, col = "black", lwd = 1.1)) }
GeomMarker <- ggproto("GeomMarker", Geom, required_aes = c("x", "y", "shape"), default_aes = aes(),
  draw_key = function(data, params, size) mk(.5, .5, data$shape),
  draw_panel = function(data, panel_params, coord) { co <- coord$transform(data, panel_params)
    grid::gTree(children = do.call(grid::gList, lapply(seq_len(nrow(co)), function(i) mk(co$x[i], co$y[i], co$shape[i])))) })
geom_marker <- function(mapping = NULL) layer(geom = GeomMarker, mapping = mapping, stat = "identity", position = "identity", show.legend = TRUE, inherit.aes = TRUE)
p1 <- ggplot(df, aes(x, k)) +
  geom_rect(data=band, inherit.aes=FALSE, aes(xmin=-Inf, xmax=Inf, ymin=lo, ymax=hi), fill=BAND_LIGHT) +
  geom_hline(data=band, inherit.aes=FALSE, aes(yintercept=realmed), color=RED, linewidth=.35) +
  geom_step(aes(group=slice), color="black", linewidth=.25) +
  geom_marker(aes(shape=family)) +
  geom_text(data=band, inherit.aes=FALSE, aes(x=.7, y=10.75, label=anno), hjust=0, size=2.9, color="black") +
  geom_text(data=band[1, ], inherit.aes=FALSE, aes(x=.7, y=hi - .42), label="middle 95% of the 200 twins", hjust=0, size=3.0, fontface="italic", color="black") +
  geom_text(data=band[1, ], inherit.aes=FALSE, aes(x=.7, y=realmed + .45), label="median count in the data", hjust=0, size=3.0, fontface="italic", color=RED) +
  facet_wrap(~slice, ncol=2) + scale_shape_manual(values=c(spherical="sph", diagonal="dia", ellipsoidal="ell")) +
  scale_y_continuous(breaks=c(1,2,4,6,8,10), limits=c(.5,11.1)) + scale_x_continuous(breaks=NULL, limits=c(.4, 14.6)) +
  labs(x="The 14 covariance models, sorted by count", y="Count  (number of components selected)", shape=NULL) + th
ggsave(file.path(FIG, "fig1_spec_curve_null_median.png"), p1, width=9, height=9.3, dpi=DPI, device=ragg::agg_png)

## ---- Figure S1: CCFI by trait ----
traits <- c("NEO_Neuroticism","NEO_Extraversion","NEO_Openness","NEO_Agreeableness","NEO_Conscientiousness",
            "HEX_HonestyHumility","HEX_Emotionality","HEX_eXtraversion","HEX_Agreeableness","HEX_Conscientiousness","HEX_Openness")
tlab   <- c("Neuroticism","Extraversion","Openness","Agreeableness","Conscientiousness",
            "Honesty-Humility","Emotionality","eXtraversion","Agreeableness","Conscientiousness","Openness")
d2 <- do.call(rbind, Map(function(t,l){
  r <- readRDS(file.path(OUT, paste0("ccfi_", t, ".rds"))); v <- c(r$CCFI.MAMBAC, r$CCFI.MAXEIG)
  data.frame(trait=t, lab=l, mean=mean(v), lo=min(v), hi=max(v),
             inst=ifelse(grepl("^NEO", t), "NEO-120", "HEXACO")) }, traits, tlab))
d2$trait <- factor(d2$trait, levels=rev(traits)); d2$inst <- factor(d2$inst, levels=c("NEO-120","HEXACO"))
zone <- data.frame(inst=factor("NEO-120", levels=levels(d2$inst)), x=c(.30,.50,.605), lab=c("dimensional","ambiguous","categorical"), col=c("black","black",RED))
p2 <- ggplot(d2, aes(mean, trait)) +
  annotate("rect", xmin=.45, xmax=.55, ymin=-Inf, ymax=Inf, fill=BAND_LIGHT) +
  geom_vline(xintercept=.45, linetype="22", linewidth=.3) + geom_vline(xintercept=.55, linewidth=.4, color=RED) +
  geom_segment(aes(x=lo, xend=hi, yend=trait), linewidth=.4) +
  geom_point(aes(shape=inst), size=3, stroke=.8, fill="white") +
  geom_text(data=zone, aes(x=x, y=5.75, label=lab, color=col), size=3.3, fontface="italic", vjust=0) + scale_color_identity() +
  facet_grid(inst ~ ., scales="free_y", space="free") +
  scale_shape_manual(values=c("NEO-120"=16, "HEXACO"=21), guide="none") +
  scale_y_discrete(labels=setNames(d2$lab, as.character(d2$trait)), expand=expansion(add=c(.6, 1.1))) +
  scale_x_continuous(limits=c(.15,.66), breaks=c(.2,.3,.45,.55)) +
  labs(x="Comparison curve fit index (CCFI)", y=NULL) + th + theme(strip.text.y=element_text(angle=0))
ggsave(file.path(FIG, "figS1_ccfi_by_trait.png"), p2, width=8.6, height=5.6, dpi=DPI, device=ragg::agg_png)
cat("wrote figures/fig1_spec_curve_null_median.png and figures/figS1_ccfi_by_trait.png\n")
