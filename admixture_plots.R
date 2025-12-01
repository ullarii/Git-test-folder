setwd("C:/Users/riihiull/Documents")

library(tidyverse)

Qfile  <- "plink_output_MJ.5.Q"      # ADMIXTURE Q file

famfile <- "plink_output_MJ.fam"     # FAM file from PLINK

metadatafile <- "Aland23_DNA_samples.csv"

#Read admixture output
Q <- read.table(Qfile, header = FALSE)

#Read FAM file to extract sample names
fam <- read.table(famfile, header = FALSE)

# Combine V1 and V2 into a single ID
fam_ID <- fam %>%
  mutate(Specimen_ID = paste0(V1, "_", V2))

sample_names <- fam_ID$Specimen_ID                   
rownames(Q) <- sample_names

#Read metadata containing population info
meta <- read.csv(metadatafile, sep = ";")

#Filter for species
meta <- filter(meta, Species == "Maniola jurtina")

#Merge metadata with Q matrix
Q$Specimen_ID <- rownames(Q)

df <- meta %>%
  left_join(Q, by = "Specimen_ID")

# First ensure Landscape is a factor with desired order
df$Landscape <- factor(df$Landscape, levels = c("A", "M"))
# You can rename the labels if preferred:
levels(df$Landscape) <- c("Agriculture", "Meadow")

# Order individuals within each population by their highest ancestry component
df$order <- apply(df[, grep("^V", colnames(df))], 1, which.max)

df <- df %>%
  arrange(Landscape, Location, order)

# Order index used to place vertical lines later
df$order_index <- seq_len(nrow(df))

# Compute boundaries between Locations (x positions of separators)
location_boundaries <- df %>%
  group_by(Location) %>%
  summarise(x = max(order_index)) %>%
  pull(x)

location_midpoints <- df %>%
  group_by(Location) %>%
  summarise(
    xmin = min(order_index),
    xmax = max(order_index),
    midpoint = (xmin + xmax) / 2
  )

#Convert to long format
df_long <- df %>%
  pivot_longer(
    cols = starts_with("V"),
    names_to = "cluster",
    values_to = "proportion"
  )


#Plot
p <- ggplot(df_long, aes(x = Specimen_ID, y = proportion, fill = cluster)) +
  geom_bar(stat = "identity", width = 1) +
  geom_vline(xintercept = location_boundaries + 0.5, 
             colour = "black", linetype = "dashed", linewidth = 0.4) +
  scale_fill_brewer(palette = "Set2") +
  facet_grid(. ~ Location, Landscape, scales = "free_x", space = "free_x") +
  theme_bw() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.spacing = unit(0.2, "lines"),
    strip.text = element_text(size = 12)
  ) +
  ylab("Ancestry proportion") +
  xlab("Individuals") +
  guides(fill = guide_legend(title = "Cluster (K=5)"))

#Change label colours
library(gtable)
library(grid)

color_facet_strips <- function(p, strip_colors) {
  g <- ggplotGrob(p)
  strip_cols <- strip_colors
  
  # strip-t are top strips for column facets
  strip_ids <- grep("strip-t", g$layout$name)
  
  for (i in seq_along(strip_ids)) {
    strip_index <- strip_ids[i]
    bg <- g$grobs[[strip_index]]$grobs[[1]]
    bg$gp$fill <- strip_cols[i]
    g$grobs[[strip_index]]$grobs[[1]] <- bg
  }
  
  grid.newpage()
  grid.draw(g)
}

strip_cols <- c("yellow", "#4CAF50")

color_facet_strips(p, strip_cols)
