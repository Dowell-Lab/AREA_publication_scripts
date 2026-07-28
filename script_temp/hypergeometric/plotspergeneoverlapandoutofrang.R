library(ggplot2)

#-----------------------------------------
# step 1: set variables (they have to match what you already ran in makeZscorebasedonD21.T)
#-----------------------------------------


howmanystd=2
numberofbootstraps=100


#-----------------------------------------
# step 2: Read in the files
#-----------------------------------------

#step 1 read in the variables
cfg <- read.csv("/Users/allenma/AREA_publication_scripts/figure_scripts/file_locations.csv",
                header = FALSE,
                stringsAsFactors = FALSE)
colnames(cfg) <- c("var", "path")  # first = variable name, second = file path


for (i in seq_len(nrow(cfg))) {
  nm  <- cfg$var[i]
  pth <- cfg$path[i]
  
  # skip rows with no name
  if (is.na(nm) || nm == "") next
  
  # allow missing path entries (e.g., Kalisto_tpm_df) to become NA
  assign(nm, if (is.na(pth) || pth == "") NA_character_ else pth, envir = .GlobalEnv)
}


outdir="/Shares/down/public/INLCUDE_2024/AREA_paper_2025/output_data/normcountzcoreD21/"
outdir2 = "/Shares/down/public/INLCUDE_2024/AREA_paper_2025/output_data/normcountzcoreD21/newfig1/"
simplewhichdf <- read.csv(simplewhich, row.names = 1)
comorbiddf = read.csv(HTP_Hakonarson_Disease_MONDO_df, row.names = 1) #n=996
whichT21df <- read.csv(whichT21_participant) #n=996
gtf <- read_tsv(gtf_first_400,
                comment = "#",
                col_names = c("seqname","source","feature","start","end",
                              "score","strand","frame","attributes"),
                col_types = "ccccicccc"
)

gtf <- gtf %>%
  mutate(
    gene_id   = str_match(attributes, "gene_id \"([^\"]+)\"")[, 2],
    gene_name = str_match(attributes, "gene_name \"([^\"]+)\"")[, 2],
    gene_type = str_match(attributes, "gene_type \"([^\"]+)\"")[, 2]
  ) %>% filter(gene_type=="protein_coding")



switch_names <- gtf %>% select(gene_id, gene_name) %>% unique()

chroms <- unique(gtf$seqname)[1:25]

gtf_chr21 <- gtf %>% filter(seqname=="chr21")
gtf_chr22 <- gtf %>% filter(seqname=="chr22")
gtf_main_chroms <- gtf %>% filter(seqname %in% chroms)

#normcountsdf <- read.csv(
#  HTP_normcounts_patientid,
#  row.names = 1,        # use first column as rownames
#) #rows are people columns are genenames, need to flip
#rownames(normcountsdf) <- normcountsdf$Participant
#normcountsdf <- normcountsdf %>% select(-Participant)


#zcorenormcounts <- read.csv(paste0(outdir, "zscorepergene_rowparticipants.csv"))
#modzcorenormcounts <- read.csv(paste0(outdir, "modifiedzscore_medianmad_rowparticipants.csv"))
pergeneHTPstats <- read.csv(paste0(outdir, "pergene_values_match_zscorepergene_rowparticipants_stdtohigh",howmanystd,"subsampletohigh",numberofbootstraps, ".csv"))


#-----------------------------------------
# step 3: clean up dfs we will use, add log values
#-----------------------------------------

log_cols <- function(df, cols, prefix = "log_") {
  for (nm in cols) {
    new_n <- paste0(prefix, nm)
    df[[new_n]] <- log(df[[nm]])
  }
  df
}
pergeneHTPstats$medianratio <- pergeneHTPstats$T21median/pergeneHTPstats$D21median
pergeneHTPstats$exp_ratio_ratio <- pergeneHTPstats$T21trimmedmaxfc/pergeneHTPstats$D21trimmedmaxfc


pergeneHTPstats <- log_cols(
  pergeneHTPstats,
  cols = c(
    "medianratio", "exp_ratio_ratio"),
  prefix = "log_"
)

pergeneHTPstats_chr21 <- pergeneHTPstats %>% filter(on_21==TRUE)
pergeneHTPstats_chr22 <- pergeneHTPstats %>% filter(gene_name %in% gtf_chr22$gene_name)


pergeneHTPstats_chr21_no_low_exp = pergeneHTPstats_chr21 %>% filter(D21median>100)

plotgenes <- c("RCAN1", "ADAMTS1", "SAMSN1")
#plotgenes <- c("", "", "")

pergeneHTPstats_chr21$label <- ifelse(pergeneHTPstats_chr21$gene_name %in% plotgenes, pergeneHTPstats_chr21$gene_name, "")



#-----------------------------------------
# step 4: Plot D21 vs T21 median and expression ratio
#-----------------------------------------



ggplot(pergeneHTPstats_chr21, aes(x=D21median, y=T21median))+geom_point()+geom_abline(slope = 1.5, intercept = 0)


ggplot(pergeneHTPstats_chr21, aes(x=D21median, y=T21median))+geom_point()+geom_abline(slope = 1.5, intercept = 0)+coord_cartesian(ylim=c(0,1000), xlim=c(0,1000))

ggplot(pergeneHTPstats_chr21, aes(x=D21median, y=T21median))+geom_point()+geom_abline(slope = 1.5, intercept = 0)+coord_cartesian(ylim=c(1000,10000), xlim=c(1000,10000))


p <- ggplot(pergeneHTPstats_chr21,
            aes(x = log_D21median, y = log_T21median, alpha=log_D21median)) +
  geom_point() +
  geom_abline(slope = 1, intercept = log(1.5), color = "red") +
  geom_abline(slope = 1, intercept = 0, color = "black") +
  scale_x_continuous(
    name   = "D21 median",
    labels = ~ round(exp(.x))  # back-transform ticks
  ) +
  scale_y_continuous(
    name   = "T21 median",
    labels = ~ round(exp(.x))
  ) +
  theme_bw()+
  theme(legend.position = "none")


p

#forpaper-----------------------------------------


max_val <- max(pergeneHTPstats_chr21$log_D21median,
               pergeneHTPstats_chr21$log_T21median,
               na.rm = TRUE)

p <- ggplot(pergeneHTPstats_chr21,
            aes(x = log_D21median, y = log_T21median, size=log_D21median)) +
  geom_point(color="lightgrey") +
  geom_abline(slope = 1, intercept = log(1.5), color = "#1b7939", linetype = "dashed") +
  geom_abline(slope = 1, intercept = 0, color = "#742881") +
  theme_bw()+
  theme(legend.position = "none")+labs(
    x = "Log median expression (D21)",
    y = "Log median expression (T21)"
  )+scale_size_continuous(
    range = c(0.001, 2),   # smaller min/max sizes; tweak to taste
    guide = "none")+coord_cartesian(xlim = c(0, max_val),
                      ylim = c(0, max_val))
p


ggsave(paste0(outdir2, "median_D21_vs_T21.png"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )
ggsave(paste0(outdir2, "median_D21_vs_T21.svg"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )




p <- ggplot(pergeneHTPstats_chr21,
            aes(x = log_D21median, y = log_T21median, size=log_D21median)) +
  geom_point(color="lightgrey") +
  geom_abline(slope = 1, intercept = log(1.5), color = "#1b7939", linetype = "dashed") +
  geom_abline(slope = 1, intercept = 0, color = "#742881") +
  theme_bw()+
  theme(legend.position = "none")+coord_cartesian(xlim=c(4.5,9), ylim=c(4.5,9))+labs(
    x = "Log median expression (D21)",
    y = "Log median expression (T21)"
  )+scale_size_continuous(
    range = c(0.001, 2),   # smaller min/max sizes; tweak to taste
    guide = "none")+geom_text(
      data = subset(pergeneHTPstats_chr21_no_low_exp, gene_name %in% plotgenes),
      aes(label = gene_name),
      color = "black",
      vjust = -0.5
    )+geom_point(
      data  = subset(pergeneHTPstats_chr21_no_low_exp, gene_name %in% plotgenes),
      aes(
        x = log_D21trimmedmaxfc,
        y = log_T21trimmedmaxfc
      ),
      inherit.aes = FALSE,
      shape  = 21,           # or 1 for a simple hollow circle
      fill   = NA,           # no fill
      color  = "black",      # outline color
      stroke = 0.7           # thickness of outline
    ) 

p


ggsave(paste0(outdir2, "median_D21_vs_T21_zoomin.png"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )
ggsave(paste0(outdir2, "median_D21_vs_T21_zoomin.svg"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )


#endforpaper-----------------------------------------


p<- ggplot(pergeneHTPstats_chr21, aes(x=log_D21trimmedmaxfc, y=log_T21trimmedmaxfc, alpha=log_D21median))+geom_point()+geom_abline(slope = 1, intercept = log(1.5), color="red")+geom_abline(slope = 1, intercept = 0, color="black")+theme_bw()+
  theme(legend.position = "none")+geom_abline(slope = 1, intercept = log(1.5), color = "#1b7939", linetype = "dashed") +
  geom_abline(slope = 1, intercept = 0, color = "#742881") 
p

ggsave(paste0(outdir, "expression_ratio_trimmed_fc_max_D21_vs_T21.png"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )
ggsave(paste0(outdir, "expression_ratio_trimmed_fc_max_D21_vs_T21.svg"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )
#here


p<- ggplot(pergeneHTPstats_chr21, aes(x=log_D21trimmedmaxfc, y=log_T21trimmedmaxfc, alpha=log_D21median))+geom_point()+geom_abline(slope = 1, intercept = log(1.5), color="red")+geom_abline(slope = 1, intercept = 0, color="black")+theme_bw()+
  theme(legend.position = "none")+coord_cartesian(xlim=c(0.2,1.2), ylim=c(0.2,1.2))+geom_abline(slope = 1, intercept = log(1.5), color = "#1b7939", linetype = "dashed") +
  geom_abline(slope = 1, intercept = 0, color = "#742881") 
p

ggsave(paste0(outdir, "expression_ratio_trimmed_fc_max_D21_vs_T21_zoomin.png"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )
ggsave(paste0(outdir, "expression_ratio_trimmed_fc_max_D21_vs_T21_zoomin.svg"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )

p<- ggplot(pergeneHTPstats_chr21, aes(x=D21CV, y=T21CV, alpha=log_D21median))+geom_point()+geom_abline(slope = 1.5, intercept = 0, color="red")+geom_abline(slope = 1, intercept = 0, color="black")+theme_bw()+coord_cartesian(ylim=c(0,2.5), xlim=c(0,2.5))+
  theme(legend.position = "none")

p

p <- ggplot(pergeneHTPstats_chr21,
            aes(x = log_D21CV, y = log_T21CV, alpha=log_D21median)) +
  geom_point() +
  geom_abline(slope = 1, intercept = log(1.5), color = "red") +
  geom_abline(slope = 1, intercept = 0, color = "black") +
  theme_bw()

p

ggsave(paste0(outdir, "CV_D21_vs_T21.png"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )
ggsave(paste0(outdir, "CV_D21_vs_T21.svg"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )

#-----------------------------------------
# step 5: Plot overlaps
#-----------------------------------------




ggplot(pergeneHTPstats_chr21, aes(y=overlap, x=D21trimmedmaxfc, alpha = log_D21median))+geom_point()


ggplot(pergeneHTPstats_chr21_no_low_exp, aes(y=overlap, x=D21CV, alpha = log_D21median))+geom_point()+theme_bw()+coord_cartesian(ylim=c(0,1))

p <- ggplot(pergeneHTPstats_chr21, aes(y=overlap, x=D21CV, alpha = log_D21median))+geom_point()+theme_bw()+coord_cartesian(ylim=c(0,1))

p

ggsave(paste0(outdir, "overlap_score.png"), p)


p <- ggplot(pergeneHTPstats_chr21_no_low_exp, aes(y=overlap, x=D21CV, alpha = log_D21median))+geom_point()+theme_bw()+coord_cartesian(ylim=c(0,1), xlim=c(0,1))

p

ggsave(paste0(outdir, "overlap_score_trimmed.png"), p)

p <- ggplot(pergeneHTPstats_chr21_no_low_exp, aes(y=overlap, x=D21trimmedmaxfc, alpha = log_D21median))+geom_point()+theme_bw()+coord_cartesian(ylim=c(0,1))
p

ggsave(paste0(outdir, "overlap_score_trimmedfcmax.png"), p)

p <- ggplot(pergeneHTPstats_chr21_no_low_exp, aes(y=overlap, x=D21trimmedmaxfc, alpha = log_D21median))+geom_point()+theme_bw()+coord_cartesian(ylim=c(0,1), xlim=c(1,4))
p

ggsave(paste0(outdir, "overlap_score_trimmed_trimmed_fcmax.png"), p)


pergeneHTPstats_chr21_no_low_exp %>% filter(gene_name %in% plotgenes)


p <- ggplot(pergeneHTPstats_chr21_no_low_exp, aes(y=overlap, x=D21trimmedmaxfc, alpha = log_D21median))+geom_point()+theme_bw()+coord_cartesian(ylim=c(0,1), xlim=c(1,4))
p

ggsave(paste0(outdir, "overlap_score_trimmed_trimmed_fcmax.png"), p)




p <- ggplot(pergeneHTPstats_chr21_no_low_exp, aes(y=overlap, x=D21trimmedmaxfc, alpha = log_D21median))+geom_point()+
  theme_bw()+coord_cartesian(ylim=c(0,1), xlim=c(1,3))+geom_text(
    data = subset(pergeneHTPstats_chr21_no_low_exp, gene_name %in% plotgenes),
    aes(label = gene_name),
    color = "red",
    vjust = -0.5
  )+geom_point(
    data = subset(pergeneHTPstats_chr21_no_low_exp, gene_name %in% plotgenes),
    color = "red",
    alpha = 1,
    size = 2
  )

p

ggsave(paste0(outdir, "overlap_score_trimmed_trimmed_fcmax_for_paper.png"), p)


p <- ggplot(pergeneHTPstats_chr21,
            aes(y = overlap, x=log_D21trimmedmaxfc, alpha=log_D21median)) +
  geom_point() +
  theme_bw()+
  theme(legend.position = "none")

p

p <- ggplot(pergeneHTPstats_chr21,
            aes(y = overlap, x=log_D21trimmedmaxfc, alpha=log_T21trimmedmaxfc)) +
  geom_point() +
  theme_bw()+
  theme(legend.position = "none")+coord_cartesian(xlim=c(0.18,1.5))

p


p <- ggplot(pergeneHTPstats_chr21,
            aes(y = log_T21trimmedmaxfc, x=log_D21trimmedmaxfc, alpha=overlap)) +
  geom_point() +
  theme_bw()+coord_cartesian(xlim=c(0.18,1.5), ylim=c(0.18,1.5))

p

p <- ggplot(
  pergeneHTPstats_chr21,
  aes(
    x  = log_D21trimmedmaxfc,
    y  = log_T21trimmedmaxfc,
    alpha = overlap
  )
) +
  geom_point(color = "black") +   # all points black
  scale_alpha_continuous(range = c(0, 1), limits = c(0, 1)) +
  theme_bw() +
  coord_cartesian(xlim = c(0.18, 1.5), ylim = c(0.18, 1.5))

p

p <- ggplot(
  pergeneHTPstats_chr21,
  aes(
    x = log_D21trimmedmaxfc,
    y = log_T21trimmedmaxfc,
    color = overlap
  )
) +
  geom_point() +
  scale_color_gradient(
    low = "white",
    high = "black",
    limits = c(0, 1)
  ) +
  theme_bw() +
  coord_cartesian(xlim = c(0.18, 1.5), ylim = c(0.18, 1.5))

p

p <- ggplot(
  pergeneHTPstats_chr21,
  aes(
    x = log_D21trimmedmaxfc,
    y = log_T21trimmedmaxfc,
    color = overlap, size=log_D21median
  )
) +
  geom_point() +
  scale_color_gradient2(
    low = "blue",
    mid = "magenta",
    high = "red",
    midpoint = 0.5,
    limits = c(0, 1)
  ) +
  theme_bw() +
  coord_cartesian(xlim = c(0.18, 1.5), ylim = c(0.18, 1.5))

p

p <- ggplot(
  pergeneHTPstats_chr21,
  aes(
    x = log_D21trimmedmaxfc,
    y = log_T21trimmedmaxfc,
    color = overlap, size=log_D21median
  )
) +
  geom_point() +
  scale_color_gradient2(
    low = "blue",
    mid = "magenta",
    high = "red",
    midpoint = 0.5,
    limits = c(0, 1)
  ) +
  theme_bw() 

p

#forpaper-----------------------------------------

tmp <- pergeneHTPstats_chr21$log_D21trimmedmaxfc
tmp[!is.finite(tmp)] <- NA
max_val_D21 <- max(tmp, na.rm = TRUE)
tmp <- pergeneHTPstats_chr21$log_T21trimmedmaxfc
tmp[!is.finite(tmp)] <- NA
max_val_T21 <- max(tmp, na.rm = TRUE)
max_val <- max(c(max_val_D21, max_val_T21))


p <- ggplot(
  pergeneHTPstats_chr21,
  aes(
    x     = log_D21trimmedmaxfc,
    y     = log_T21trimmedmaxfc,
    color = overlap, 
    size=log_D21median
  )
) +
  geom_point() +
  scale_color_gradient2(
    low      = "red",
    mid      = "lightgrey",
    high     = "blue",
    midpoint = 0.5,
    limits   = c(0, 1)
  ) +
  theme_bw()+labs(
    x = "Expression ratio (D21)",
    y = "Expression ratio (T21)",
    color  = "Overlap coefficient"
  )+geom_abline(slope = 1, intercept = log(1.5), color = "#1b7939", linetype = "dashed") +
  geom_abline(slope = 1, intercept = 0, color = "#742881") +scale_size_continuous(
    range = c(0.001, 2),   # smaller min/max sizes; tweak to taste
    guide = "none")+coord_cartesian(xlim = c(0, max_val),
                                     ylim = c(0, max_val))

p

#for fig
ggsave(paste0(outdir2, "expression_ratio_trimmed_fc_max_D21_vs_T21_coloroverlap.png"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )
ggsave(paste0(outdir2, "expression_ratio_trimmed_fc_max_D21_vs_T21_coloroverlap.svg"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )


p <- ggplot(
  pergeneHTPstats_chr21,
  aes(
    x     = log_D21trimmedmaxfc,
    y     = log_T21trimmedmaxfc,
    color = overlap,size=log_D21median
  )
) +
  geom_point() +
  scale_color_gradient2(
    low      = "red",
    mid      = "lightgrey",
    high     = "blue",
    midpoint = 0.5,
    limits   = c(0, 1)
  ) +
  theme_bw()+
  coord_cartesian(xlim = c(0.18, 1.5), ylim = c(0.18, 1.5))+labs(
    x = "Expression ratio (D21)",
    y = "Expression ratio (T21)",
    color  = "Overlap coefficient"
  )+geom_abline(slope = 1, intercept = log(1.5), color = "#1b7939", linetype = "dashed") +
  geom_abline(slope = 1, intercept = 0, color = "#742881") +geom_text(
    data = subset(pergeneHTPstats_chr21_no_low_exp, gene_name %in% plotgenes),
    aes(label = gene_name),
    color = "black",
    vjust = -0.5
  )+geom_point(
    data  = subset(pergeneHTPstats_chr21_no_low_exp, gene_name %in% plotgenes),
    aes(
      x = log_D21trimmedmaxfc,
      y = log_T21trimmedmaxfc
    ),
    inherit.aes = FALSE,
    shape  = 21,           # or 1 for a simple hollow circle
    fill   = NA,           # no fill
    color  = "black",      # outline color
    stroke = 0.7           # thickness of outline
  ) +scale_size_continuous(
    range = c(0.001, 2),   # smaller min/max sizes; tweak to taste
    guide = "none")

p

ggsave(paste0(outdir2, "expression_ratio_trimmed_fc_max_D21_vs_T21_coloroverlap_zoomin.png"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )
ggsave(paste0(outdir2, "expression_ratio_trimmed_fc_max_D21_vs_T21_coloroverlap_zoomin.svg"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )

#forpaper-----------------------------------------



df_T21overD21 <- pergeneHTPstats_chr21 %>% select(ENSEMBL, log_medianratio, log_exp_ratio_ratio,log_D21median) %>%
  pivot_longer(
    cols = c(log_medianratio, log_exp_ratio_ratio),
    names_to = "metric",
    values_to = "value"
  )


p <- ggplot(df_T21overD21, aes(x = metric, y = value)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(alpha = 0.2, aes(size = log_D21median)) +
  geom_hline(yintercept = log(1.5), color = "#1b7939", linetype = "dashed") +
  geom_hline(yintercept = log(1), color = "#742881") +
  scale_x_discrete(labels = c(
    medianratio = "Median ratio",
    exp_ratio_ratio = "Exp ratio"
  )) +
  theme_classic() +
  coord_cartesian(ylim = c(-1, 1))+scale_size_continuous(
    range = c(0.001, 2)   # smaller min/max sizes; tweak to taste
  ) +labs(
    x = "",
    y = "T21/D21",
    color  = "", 
    size="Disomic expression"
  )
p


ggsave(paste0(outdir, "violin_ratioT21overD21.png"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )
ggsave(paste0(outdir, "violin_ratioT21overD21.svg"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )



p <- ggplot(
  pergeneHTPstats_chr21,
  aes(
    x     = log_D21trimmedmaxfc,
    y     = log_T21trimmedmaxfc,
    color = overlap,
    size  = log_D21median
  )
) +
  geom_point() +
  scale_color_gradient2(
    low      = "red",
    mid      = "lightgrey",
    high     = "blue",
    midpoint = 0.5,
    limits   = c(0, 1)
  ) +
  scale_size_continuous(
    range = c(0.001, 2),   # smaller min/max sizes; tweak to taste
    guide = "none") +
  theme_bw()+labs(
    x = "Expression ratio (D21)",
    y = "Expression ratio (T21)",
    color  = "Overlap coefficient"
  )

p

ggsave(paste0(outdir, "expression_ratio_trimmed_fc_max_D21_vs_T21_coloroverlap_sizetoo.png"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )
ggsave(paste0(outdir, "expression_ratio_trimmed_fc_max_D21_vs_T21_coloroverlap_sizetoo.svg"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )


p <- ggplot(
  pergeneHTPstats_chr21,
  aes(
    x     = log_D21trimmedmaxfc,
    y     = log_T21trimmedmaxfc,
    color = overlap,
    size  = log_D21median
  )
) +
  geom_point() +
  scale_color_gradient2(
    low      = "red",
    mid      = "lightgrey",
    high     = "blue",
    midpoint = 0.5,
    limits   = c(0, 1)
  ) +
  scale_size_continuous(
    range = c(0.001, 2)   # smaller min/max sizes; tweak to taste
  ) +
  theme_bw()+
  coord_cartesian(xlim = c(0.18, 1.5), ylim = c(0.18, 1.5))+labs(
    x = "Expression ratio (D21)",
    y = "Expression ratio (T21)",
    color  = "Overlap coefficient"
  )

p

ggsave(paste0(outdir, "expression_ratio_trimmed_fc_max_D21_vs_T21_coloroverlap_zoomin_sizetoo.png"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )
ggsave(paste0(outdir, "expression_ratio_trimmed_fc_max_D21_vs_T21_coloroverlap_zoomin_sizetoo.svg"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )



#-----------------------------------------
# step X: Plot number of people out of range
#-----------------------------------------




ggplot(pergeneHTPstats_chr21) +
  # vertical band (still based on T21 sampling stats)
  annotate(
    "rect",
    xmin = pergeneHTPstats_chr21$perentpop2high_T21_sampling_min,
    xmax = pergeneHTPstats_chr21$perentpop2high_T21_sampling_max,
    ymin = pergeneHTPstats_chr21$perentpop2high_simT21 - 0.01,
    ymax = pergeneHTPstats_chr21$perentpop2high_simT21 + 0.01,
    fill = "lightblue", alpha = 0.2
  ) +
  # T21 points (red)
  geom_point(aes(x = perentpop2high_T21, y = perentpop2high_simT21), color = "red") +
  # D21 points (blue)
  geom_point(aes(x = perentpop2high_D21, y = perentpop2high_simT21), color = "blue" ) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  theme_bw() +
  labs(
    x = "percentage of individuals with T21 or D21 too high for this gene",
    y = "percentage of simulated T21 individuals too high for this gene"
  )


p<-ggplot(pergeneHTPstats_chr21) +
  # vertical band (still based on T21 sampling stats)
  annotate(
    "rect",
    xmin = pergeneHTPstats_chr21$perentpop2high_T21_sampling_min,
    xmax = pergeneHTPstats_chr21$perentpop2high_T21_sampling_max,
    ymin = pergeneHTPstats_chr21$perentpop2high_simT21 - 0.01,
    ymax = pergeneHTPstats_chr21$perentpop2high_simT21 + 0.01,
    fill = "lightgrey", alpha = 0.2
  )  +
  # T21 points (red)
  geom_point(aes(x = perentpop2high_T21, y = perentpop2high_simT21), color = "#1b7939")  +
  geom_abline(intercept = 0, slope = 1, color = "#1b7939", linetype = "dashed", linewidth = 1) + # Adds the 1:1 line
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  theme_bw() +
  labs(
    x = "% of those with T21 above disomic range",
    y = "% of simulated T21 above disomic range"
  )

p

p<-ggplot(pergeneHTPstats_chr21) +
  # vertical band (still based on T21 sampling stats)
  annotate(
    "rect",
    xmin = pergeneHTPstats_chr21$perentpop2high_T21_sampling_min,
    xmax = pergeneHTPstats_chr21$perentpop2high_T21_sampling_max,
    ymin = pergeneHTPstats_chr21$perentpop2high_simT21 - 0.01,
    ymax = pergeneHTPstats_chr21$perentpop2high_simT21 + 0.01,
    fill = "lightgrey", alpha = 0.2
  )  +
  # T21 points (red)
  geom_point(aes(x = perentpop2high_T21_sampling_median, y = perentpop2high_simT21,size=log_D21median),color = "#1b7939")  +
  geom_abline(intercept = 0, slope = 1, color = "#1b7939", linetype = "dashed", linewidth = 1) + # Adds the 1:1 line
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  theme_bw() +
  scale_size_continuous(
    range = c(0.001, 2)   # smaller min/max sizes; tweak to taste
  )+
  labs(
    x = "% of those with T21 above disomic range",
    y = "% of simulated T21 above disomic range", 
    size = "Disomic expression ratio"
  )

p



p
#forpaper-----------------------------------------


p<-ggplot(pergeneHTPstats_chr21) +
  # vertical band (still based on T21 sampling stats)
  annotate(
    "rect",
    xmin = pergeneHTPstats_chr21$perentpop2high_T21_sampling_min,
    xmax = pergeneHTPstats_chr21$perentpop2high_T21_sampling_max,
    ymin = pergeneHTPstats_chr21$perentpop2high_simT21 - 0.01,
    ymax = pergeneHTPstats_chr21$perentpop2high_simT21 + 0.01,
    fill = "lightgreen", alpha = 0.7
  )  +
  # T21 points (red)
  geom_point(aes(x = perentpop2high_T21_sampling_median, y = perentpop2high_simT21, size=log_D21median),color = "#1b7939")  +
  geom_abline(intercept = 0, slope = 1, color = "black", linetype = "dashed", linewidth = 1) + # Adds the 1:1 line
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  theme_bw() +
  scale_size_continuous(
    range = c(0.001, 2),   # smaller min/max sizes; tweak to taste
    guide = "none"
    )+
  labs(
    x = "% of those with T21 above disomic range",
    y = "% of simulated T21 above disomic range", 
  )

p



# save as SVG
ggplot2::ggsave(
  filename = paste0(outdir2,"percentofpeople_",howmanystd,"tohigh_T21_simT21.",numberofbootstraps,".svg"),
  plot     = p,
  width    = 6,  # in inches; adjust as needed
  height   = 6
)

ggplot2::ggsave(
  filename = paste0(outdir2,"percentofpeople_",howmanystd,"tohigh_T21_simT21.",numberofbootstraps ,".png"),
  plot     = p,
  width    = 6,  # in inches; adjust as needed
  height   = 6
)

#endforpaper-----------------------------------------


p<-ggplot(pergeneHTPstats_chr21) +
  # vertical band (still based on T21 sampling stats)
  annotate(
    "rect",
    xmin = pergeneHTPstats_chr21$perentpop2high_T21_sampling_min,
    xmax = pergeneHTPstats_chr21$perentpop2high_T21_sampling_max,
    ymin = pergeneHTPstats_chr21$perentpop2high_simT21 - 0.01,
    ymax = pergeneHTPstats_chr21$perentpop2high_simT21 + 0.01,
    fill = "lightgrey", alpha = 0.2
  )  +
  # T21 points (red)
  geom_point(aes(x = perentpop2high_T21_sampling_median, y = perentpop2high_simT21,size=log_D21median),color = "#1b7939")  +
  geom_abline(intercept = 0, slope = 1, color = "black", linetype = "dashed", linewidth = 1) + # Adds the 1:1 line
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  theme_bw() +
  scale_size_continuous(
    range = c(0.001, 2)   # smaller min/max sizes; tweak to taste
  )+
  labs(
    x = "% of those with T21 above disomic range",
    y = "% of simulated T21 above disomic range", 
    size = "Disomic log expression"
  )+theme(legend.position = "none")

p

# save as SVG
ggplot2::ggsave(
  filename = paste0(outdir,"percentofpeople_",howmanystd,"tohigh_T21_simT21.",numberofbootstraps,".sizeexp.svg"),
  plot     = p,
  width    = 6,  # in inches; adjust as needed
  height   = 6
)

ggplot2::ggsave(
  filename = paste0(outdir,"percentofpeople_",howmanystd,"tohigh_T21_simT21.",numberofbootstraps ,".sizeexp.png"),
  plot     = p,
  width    = 6,  # in inches; adjust as needed
  height   = 6
)


p<-ggplot(pergeneHTPstats_chr22) +
  # vertical band (still based on T21 sampling stats)
  annotate(
    "rect",
    xmin = pergeneHTPstats_chr22$perentpop2high_T21_sampling_min,
    xmax = pergeneHTPstats_chr22$perentpop2high_T21_sampling_max,
    ymin = pergeneHTPstats_chr22$perentpop2high_simT21 - 0.01,
    ymax = pergeneHTPstats_chr22$perentpop2high_simT21 + 0.01,
    fill = "lightgrey", alpha = 0.2
  )  +
  # T21 points (red)
  geom_point(aes(x = perentpop2high_T21_sampling_median, y = perentpop2high_simT21,size=log_D21median),color = "#742881")  +
  geom_abline(intercept = 0, slope = 1, color = "black", linetype = "dashed", linewidth = 1) + # Adds the 1:1 line
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  theme_bw() +
  scale_size_continuous(
    range = c(0.001, 2)   # smaller min/max sizes; tweak to taste
  )+
  labs(
    x = "% of those with T21 above disomic range",
    y = "% of simulated T21 above disomic range", 
    size = "Disomic log expression"
  )


p


p<-ggplot(pergeneHTPstats_chr21,aes(y = perentpop2high_T21, x = log_D21trimmedmaxfc, size=log_D21median)) +
  geom_point( color="#742881")  +coord_cartesian(ylim = c(0, 1), xlim = c(0.18, 1.5)) +
  theme_bw() +
  labs(
    x = "Expression ratio (D21)",
    y = "% of those with T21 above disomic range", 
    size = "Disomic log expression"
  )+scale_size_continuous(
    range = c(0.001, 2)   # smaller min/max sizes; tweak to taste
  )

p

ggplot2::ggsave(
  filename = paste0(outdir,"percentofpeople_",howmanystd,"tohigh_T21_simT21.",numberofbootstraps,".sizeexp_zoomin.svg"),
  plot     = p,
  width    = 6,  # in inches; adjust as needed
  height   = 6
)

ggplot2::ggsave(
  filename = paste0(outdir,"percentofpeople_",howmanystd,"tohigh_T21_simT21.",numberofbootstraps ,".sizeexp_zoomin.png"),
  plot     = p,
  width    = 6,  # in inches; adjust as needed
  height   = 6
)

p<-ggplot(pergeneHTPstats_chr21,aes(y = perentpop2high_T21, x = log_D21trimmedmaxfc, size=log_D21median)) +
  geom_point( color="#742881")  +coord_cartesian(ylim = c(0, 1)) +
  theme_bw() +
  labs(
    x = "Trimmed expression ratio (D21)",
    y = "% of those with T21 above disomic range", 
    size = "Disomic log expression"
  )+scale_size_continuous(
    range = c(0.001, 2)   # smaller min/max sizes; tweak to taste
  )

p

ggplot2::ggsave(
  filename = paste0(outdir,"percentofpeople_",howmanystd,"tohigh_T21_vs_Expratio.",numberofbootstraps,".sizeexp.svg"),
  plot     = p,
  width    = 6,  # in inches; adjust as needed
  height   = 6
)

ggplot2::ggsave(
  filename = paste0(outdir,"percentofpeople_",howmanystd,"tohigh_T21_vs_Expratio.",numberofbootstraps ,".sizeexp.png"),
  plot     = p,
  width    = 6,  # in inches; adjust as needed
  height   = 6
)

