#########
# Functions for data visualization and plotting
# Fabian Springer, 2024
########

require(ggrepel)
require(gghalves)
require(ggbeeswarm)
require(ggsignif)

# General plotting theme building upon the custom ggplot2 theme called "ggembl"
# ggembl can be downloaded here: https://git.embl.de/grp-zeller/ggembl
theme_paper <- ggembl::theme_presentation() +
    theme(
        axis.title = element_text(face = "bold", size = 10), # Bold axis titles
        panel.border = element_rect(fill=NA, colour='black', size=1.5),
        #axis.line = element_line(size = 1.5), # Change line thickness of axes

        axis.text = element_text(face = "bold", size = 10),
        legend.title = element_text(size=10),
        legend.text = element_text(size=8)
    )

# theme_figure <- ggembl::theme_presentation() +
#     theme(
#         axis.title = element_text(face = "bold", size = 10), # Bold axis titles
#         panel.border = element_rect(fill=NA, colour='black', size=1.5),
#         #axis.line = element_line(size = 1.5), # Change line thickness of axes

#         axis.text = element_text(face = "bold", size = 10),
#     )



leg_inside <-
    theme(
        #legend.title = element_blank(),
        legend.position = c(-0, 0),
        # legend.background = element_rect(color = "black", size = 0.5),
        legend.justification = c(0, 0),
        legend.margin = margin(6, 6, 6, 6))

leg_inside_tl <-
    theme(
        #legend.title = element_blank(),
        legend.position = c(-0, 1),
        # legend.background = element_rect(color = "black", size = 0.5),
        legend.justification = c(0, 1),
        legend.margin = margin(6, 6, 6, 6))
leg_inside_tr <-
    theme(
        #legend.title = element_blank(),
        legend.position = c(1, 1),
        # legend.background = element_rect(color = "black", size = 0.5),
        legend.justification = c(1, 1),
        legend.margin = margin(6, 6, 6, 6))
leg_inside_br <-
    theme(
        #legend.title = element_blank(),
        legend.position = c(1, 0),
        # legend.background = element_rect(color = "black", size = 0.5),
        legend.justification = c(1, 0),
        legend.margin = margin(6, 6, 6, 6))

f_create_label  <- function(name_vec){
    # Takes taxon strings as input and returns a cleaned label (e.g. s_Acinetobacter unknown species 1 -> Acinetobacter sp. [US1])
    require(dplyr)
    require(stringr)
    require(tidyr)
    df <- as_tibble(name_vec) %>%
        mutate(
            species = str_extract(value, "s__([^;]*)"), # Extract species
            genus = str_extract(value, "g__([^;]*)"), # Extract genus
            family = str_extract(value, "f__([^;]*)"), # Extract family
            order = str_extract(value, "o__([^;]*)"), # Extract order
            class = str_extract(value, "c__([^;]*)"), # Extract class
            phylum = str_extract(value, "p__([^;]*)"), # Extract phylum
            unknown_species = str_extract(species, "Unknown species(\\d+)"), # Extract the identifier for unknown species
            unknown_genus = str_extract(genus, "Unknown genus(\\d+)"),# Extract the identifier for unknown species
            lowest_known = case_when(
                !is.na(species) & !str_detect(species, "Unknown") ~ species,
                !is.na(genus) & !str_detect(genus, "Unknown") ~ genus,
                !is.na(family) & !str_detect(family, "Unknown") ~ family,
                !is.na(order) & !str_detect(order, "Unknown") ~ order,
                !is.na(class) & !str_detect(class, "Unknown") ~ class,
                TRUE ~ phylum
            ),
            lowest_assigned = case_when(
              !is.na(species) ~ species,
              !is.na(genus) ~ genus,
              !is.na(family) ~ family,
              !is.na(order) ~ order,
              !is.na(class) ~ class,
              TRUE ~ phylum
            ),
            # create the new label
            label = case_when(
                !is.na(species) & !str_detect(species, "Unknown species") ~ str_remove(species, "s__"), # Known species
                !is.na(species) & str_detect(species, "Unknown species") & !is.na(genus) & !str_detect(genus, "Unknown genus") ~ paste0(str_remove(genus, "g__"), " sp.", " [US", str_remove(unknown_species, "Unknown species"), "]"), # Unknown species, known genus
                !is.na(species) & str_detect(species, "Unknown species") ~ paste0(str_remove(lowest_known, "[a-z]__"), " [US", str_remove(unknown_species, "Unknown species"), "]"), # Unknown species, known genus
                #is.na(species) & !is.na(genus) ~ str_remove(genus, "g__"), # Species is NA but genus is known
                
                #for genus
                is.na(species) & !is.na(genus) & str_detect(genus, "Unknown genus") & !is.na(family) & !str_detect(family, "Unknown family") ~ paste0(str_remove(family, "f__"), " [UG", str_remove(unknown_genus, "Unknown genus"), "]"),
                
                TRUE ~ paste0(str_remove(lowest_known, "[a-z]__")) #Ignore everything, just return lowest known level
                #TRUE ~ paste0(str_remove(lowest_known, "[a-z]__"), " [US", str_remove(unknown_species, "Unknown species"), "]") # Known genus, unknown species or Unknown genus
            )
        )
    #df %>% glimpse()
    names_clean_vec <- df %>% pull(label)
    return(names_clean_vec)
}

f_convert_qval_pval = function(qvalues,fdr_threshold) {
    # This function is used to indicate in the volcano plots the p-value that would correspond to a given FDR threshold (e.g. 0.2)    
  
    #Function to approximate p-value from a distribution of q-values
    #copy-pasted from here: https://stats.stackexchange.com/questions/51070/how-can-i-convert-a-q-value-distribution-to-a-p-value-distribution

    # you need to know the estimate of pi0 used to create the q-value
    # that's the maximum q-value (or very, very close to it)
    qvalues_extended <- c(qvalues,fdr_threshold)
    pi0 = max(qvalues_extended)
    # compute m0, the estimated number of true nulls
    m0 = length(qvalues_extended) * pi0
    # then you multiply each q-value by the proportion of true nulls
    # expected to be under it (the inverse of how you get there from
    # the p-value):
    p_values_reconstructed <- qvalues_extended * rank(qvalues_extended) / m0
    #return the last element of the reconstructed p-values (corresponds to the fdr_threshold - p-value)
    return(p_values_reconstructed[length(p_values_reconstructed)])
}

p_to_symbol <- function(p, cutoffs = c(0.001, 0.01, 0.05), symbols = c("***", "**", "*"), ns_symbol = "n.s.") {
  # Convert p-values (or q-values) to asterisk symbols.
  # Default cutoffs follow the common convention: *** < 0.001, ** < 0.01, * < 0.05.
  # For FDR-based displays with a 0.1 threshold, pass cutoffs = c(0.001, 0.01, 0.1).
  # NA input returns NA.
  stopifnot(length(cutoffs) == length(symbols), !is.unsorted(cutoffs))
  res <- rep(ns_symbol, length(p))
  # assign from the largest cutoff down so smaller cutoffs override
  for (i in rev(seq_along(cutoffs))) {
    res[!is.na(p) & p < cutoffs[i]] <- symbols[i]
  }
  res[is.na(p)] <- NA
  return(res)
}

f_plot_volcano <- function(plot_df,xBreaks,xLims,fdr_thresh=0.2,man_y_breaks=NULL,clean_tax_names=TRUE,add_to_y_axis = 0.25){
  # Takes a dataframe with testing results and generates a volcano plot

  stopifnot(all(c("p.val_lm","effect.size","tax") %in% colnames(plot_df)))

  leg_text_size <- 8
  yName <- "P-value"
  pMethod <- "p.val_lm"

  # add column in case to a later point other p-values are used
  plot_df <- plot_df %>% mutate(p.val = p.val_lm,p.val_adj = p.val_adj_lm)

  # Get p-value equivalent of selected fdr-threshold
  q_value_threshold <- f_convert_qval_pval(qvalues = plot_df$p.val_adj_lm, fdr_threshold = fdr_thresh)


  # Define y-axis breaks if not supplied
  if(is.null(man_y_breaks)) {
    # For all except fibrosis
    man_y_breaks <- -log10(c(0.05,0.01,0.001,0.0001,0.00001))#,0.000001))    
  }  
  man_y_labs <- signif(10^-man_y_breaks,1)
  man_y_lims <- c(0,round(max(man_y_breaks+add_to_y_axis),1))

  # Check if supplied y-axis and x-axis limits are valid
  if (min(plot_df[[pMethod]]) < min(10^-(man_y_breaks))) {
    stop("smallest p-value is smaller than y-axis")
  }
  if (min(xLims) > min(plot_df$effect.size) | max(xLims) < max(plot_df$effect.size)) {
    stop("xlimits smaller than effect size")
  }

  # Clean taxon names if requested
  if (isTRUE(clean_tax_names)) {
      plot_df <- plot_df %>% mutate(lab = f_create_label(tax))
  } else {
      plot_df <- plot_df %>% mutate(lab = tax)
  }

  # extract Group names, Group numbers
  group1 <- unique(plot_df$Group1)
  g1 <- group1
  group2 <- unique(plot_df$Group2)
  g2 <- group2
  N_group1 <- unique(plot_df$N_Group1)
  N_group2 <- unique(plot_df$N_Group2)

  # Step1: Do some checks for significances etc
  plot_df <- plot_df %>%
    mutate(
      enriched_in =
        case_when(
          p.val < 0.05 & effect.size > 0 ~ group2,
          p.val < 0.05 & effect.size < 0 ~ group1,
          TRUE ~ "n.s."
        ),
      # Define whether a taxon is FDR significant or not
      fdr_sig = ifelse(p.val_adj < fdr_thresh, TRUE, FALSE),
    ) %>%
    mutate(
      enriched_in = factor(enriched_in, levels = c(g1, g2, "n.s.")),
      font = ifelse(fdr_sig, "bold.italic", "italic"), # for labeling
      group_prev = ifelse(effect.size > 0, Prev_Group2, Prev_Group1), # size based on prevalence in group
      lab := case_when(!!as.symbol(pMethod) < 0.05 | p.val_adj < fdr_thresh ~ lab, TRUE ~ "")
    )  
  # Step2: Do the actual plotting
  pt <- plot_df %>%
    ggplot(aes(x = effect.size, y = -log10(!!as.symbol(pMethod)))) +
    theme_paper +
    #geom_hline(yintercept = man_y_breaks[2:length(man_y_breaks) - 1], color = "grey", lty = "solid", lwd = 0.2) +
    geom_hline(yintercept = man_y_breaks[2:length(man_y_breaks)], color = "grey", lty = "solid", lwd = 0.2) +
    geom_hline(yintercept = -log10(0.05), color = "black", lty = "solid", lwd = 0.5) +
    geom_hline(yintercept = -log10(q_value_threshold), color = "darkgrey", lty = "dashed", lwd = 0.75) +
    # add geom_text to indicate q-value threshold
    annotate("text", x = xLims[1], y = -log10(q_value_threshold), label = paste0("q < ",fdr_thresh), hjust = -0.01, vjust = -0.75, fontface = "bold",size = 3,color = "darkgrey") +
    geom_point(
      aes(
        size = group_prev,
        fill = enriched_in
      ),
      shape = 21, color = "black", alpha = 0.75, stroke = 1
    ) +
    scale_size(range = c(2, 5), guide = guide_legend(reverse = TRUE)) + # Adjust this range as needed
    ggrepel::geom_text_repel(aes(label = lab, fontface = font),
      color = "black",
      segment.color = "black",
      size = 2,
      seed = 420
    )

  # Refine plot with legends and axis etc
  pt_res <- pt +
    theme(
      legend.box = "horizontal",
      legend.spacing.y = unit(0.1, "cm"),
      legend.position = c(.01, .99),
      legend.key.size = unit(0.75, "lines"),
      legend.justification = c(0, 1)
    ) +
    labs(fill = paste0("P < 0.05"), size = "Prevalence") +
    guides(
      color = "none",
      size = guide_legend(order = 1, reverse = T),
      fill = guide_legend(order = 2, override.aes = list(size = 2.5))
    ) +
    scale_x_continuous(breaks = xBreaks, labels = xBreaks, limits = xLims) +
    scale_y_continuous(breaks = man_y_breaks, labels = man_y_labs, name = yName, position = "left", limits = man_y_lims) +
    xlab("Enrichment effect size") + 
    annotate("text", x = xLims[1], y = -Inf, label = paste0(group1," (N=",N_group1,")"), hjust = -0.01, vjust = -0.75, fontface = "bold",size = 3) +
    annotate("text", x = xLims[2], y = -Inf, label = paste0(group2," (N=",N_group2,")"), hjust = 0.99, vjust = -0.75, fontface = "bold",size = 3)
  
  return(pt_res)
}
f_plot_volcano_fdr <- function(plot_df,xBreaks,xLims,fdr_thresh=0.05,man_y_breaks=NULL,clean_tax_names=FALSE,add_to_y_axis = 0.25,big_data_mode = FALSE,FC_thresh = 0){
  # Takes a dataframe with testing results and generates a volcano plot
  # equivalent to the volcano function but assumes p-adj. vales as input

  stopifnot(all(c("p.val_adj","effect.size","tax") %in% colnames(plot_df)))

  leg_text_size <- 8
  yName <- "-log10 q-value"
  pMethod <- "p.val_adj"


  # Define y-axis breaks if not supplied
  if(is.null(man_y_breaks)) {
    # For all except fibrosis
    man_y_breaks <- -log10(c(0.05,0.01,0.001,0.0001,0.00001))#,0.000001))    
  }  
  #man_y_labs <- signif(10^-man_y_breaks,1)
  man_y_labs <- man_y_breaks # to show -log of 
  

  man_y_lims <- c(0,round(max(man_y_breaks+add_to_y_axis),1))

  # Check if supplied y-axis and x-axis limits are valid
  if (min(plot_df[[pMethod]]) < min(10^-(man_y_breaks))) {
    stop("smallest p-value is smaller than y-axis")
  }
  if (min(xLims) > min(plot_df$effect.size) | max(xLims) < max(plot_df$effect.size)) {
    stop("xlimits smaller than effect size")
  }

  # Clean taxon names if requested
  if (isTRUE(clean_tax_names)) {
      plot_df <- plot_df %>% mutate(lab = f_create_label(tax))
  } else {
      plot_df <- plot_df %>% mutate(lab = tax)
  }

  # Define alpha, size and shape of points
  if(big_data_mode == TRUE) {
    point_alpha <- 0.5
    point_stroke  <- 0.1
  } else {
    point_alpha <- 0.75
    point_stroke  <- 1
  }



  # extract Group names, Group numbers
  group1 <- unique(plot_df$Group1)  
  group2 <- unique(plot_df$Group2)
  N_group1 <- unique(plot_df$N_Group1)
  N_group2 <- unique(plot_df$N_Group2)

  # Step1: Do some checks for significances etc
  plot_df <- plot_df %>%
    mutate(
      enriched_in =
        case_when(
          p.val_adj < fdr_thresh & effect.size > FC_thresh ~ group2,
          p.val_adj < fdr_thresh & effect.size < -FC_thresh ~ group1,
          TRUE ~ "n.s."
        ),
      # Define whether a taxon is FDR significant or not
      fdr_sig = ifelse(p.val_adj < fdr_thresh, TRUE, FALSE),
    ) %>%
    mutate(
      enriched_in = factor(enriched_in, levels = c(group1, group2, "n.s.")),
      font = ifelse(fdr_sig, "bold.italic", "italic"), # for labeling
      group_prev = ifelse(effect.size > 0, Prev_Group2, Prev_Group1), # size based on prevalence in group
      lab := case_when((!!as.symbol(pMethod) < 0.05 | p.val_adj < fdr_thresh) & lab != "." ~ lab, TRUE ~ "")
    )  
  # Step2: Do the actual plotting
  pt <- plot_df %>%
    arrange(rev(enriched_in)) %>% 
    ggplot(aes(x = effect.size, y = -log10(!!as.symbol(pMethod)))) +
    theme_paper +
    #geom_hline(yintercept = man_y_breaks[2:length(man_y_breaks) - 1], color = "grey", lty = "solid", lwd = 0.2) +
    geom_hline(yintercept = man_y_breaks[2:length(man_y_breaks)], color = "grey", lty = "solid", lwd = 0.2) +
    geom_hline(yintercept = -log10(fdr_thresh), color = "black", lty = "solid", lwd = 0.5) +    
    geom_point(
      data = plot_df %>% filter(enriched_in != "n.s."),
      aes(
        size = group_prev,
        fill = enriched_in
      ),
      shape = 21, color = "black", alpha = point_alpha,stroke = point_stroke
    ) +
    # # add second geom point for unknown compounds -> removed since lab should be controlled outside
    # geom_point(data = plot_df %>% filter(tax == ".", p.val_adj < fdr_thresh),       
    #   shape = 20, color = "black", size = 0.5
    # ) +

    scale_size(range = c(2, 5), guide = guide_legend(reverse = TRUE)) + # Adjust this range as needed
    ggrepel::geom_text_repel(aes(label = lab, fontface = font),
      color = "black",
      segment.color = "black",
      size = 2,
      seed = 420
    )

  # Refine plot with legends and axis etc
  pt_res <- pt +
    theme(
      legend.box = "horizontal",
      legend.spacing.y = unit(0.1, "cm"),
      legend.position = c(.01, .99),
      legend.key.size = unit(0.75, "lines"),
      legend.justification = c(0, 1)
    ) +
    labs(fill = paste0("q < ",fdr_thresh), size = "Prevalence") +
    guides(
      color = "none",
      size = guide_legend(order = 1, reverse = T),
      fill = guide_legend(order = 2, override.aes = list(size = 2.5))
    ) +
    scale_x_continuous(breaks = xBreaks, labels = xBreaks, limits = xLims) +
    scale_y_continuous(breaks = man_y_breaks, labels = man_y_labs, name = yName, position = "left", limits = man_y_lims) +
    xlab("Enrichment effect size") + 
    annotate("text", x = xLims[1], y = -Inf, label = paste0(group1," (N=",N_group1,")"), hjust = -0.01, vjust = -0.75, fontface = "bold",size = 3) +
    annotate("text", x = xLims[2], y = -Inf, label = paste0(group2," (N=",N_group2,")"), hjust = 0.99, vjust = -0.75, fontface = "bold",size = 3)
  
  # Add vlines if FC != 0
  if(FC_thresh != 0) {
    pt_res <- pt_res + 
      geom_vline(xintercept = FC_thresh, color = "black", linetype = "dashed", size = 0.5) +
      geom_vline(xintercept = -FC_thresh, color = "black", linetype = "dashed", size = 0.5)
  }

  # Add n.s. points - in big-data mode as grey circles without border
  if (big_data_mode == TRUE) {
    pt_res <- pt_res + geom_point(
      data = plot_df %>% filter(enriched_in == "n.s."),
      size = 2,      
      shape = 19, color = "grey", fill = "lightgrey", alpha = point_alpha
    )
  } else {
    # in normal mode as black circles with border
    pt_res <- pt_res + geom_point(
      data = plot_df %>% filter(enriched_in == "n.s."),
      aes(
        size = group_prev,
        fill = "lightgrey"
      ),
      shape = 21, color = "black", alpha = point_alpha, stroke = point_stroke
    )
  }


  return(pt_res)
}







f_boxplot_by_group <- function(plot_df,xlab,ylab,corral.width = 0.49){
    # Function to create a boxplot with half-violin and beeswarm plot
    stopifnot(all(c("Group","y") %in% colnames(plot_df)))
    stopifnot(is.factor(plot_df$Group))
    #plot the basic boxplot
    pt <-
      plot_df %>%
      ggplot(aes(x = Group, y = y, fill = Group)) +
      theme_paper +
      gghalves::geom_half_boxplot(outlier.size = -1, side = "l", errorbar.length = 0.25, notch = 0, nudge = 0.025) +
      gghalves::geom_half_violin(side = "r", nudge = 0.025, alpha = 0.1, show.legend = F) + # aes(color=Group)) +
      ggbeeswarm::geom_beeswarm(alpha = 0.25, corral = "random",corral.width = corral.width,side = 1, aes(color = Group, x = as.numeric(Group) + 0.05), pch = 16, cex = 0.75,show.legend = F) + 
      ylab(ylab) +
      xlab(xlab)      

    return(pt)
}

f_kaplan_meier <- function(survFit,title){
  # Function to create a Kaplan-Meier plots from a survFit object
  pt <- survminer::ggsurvplot(survFit,
      title = title,
      conf.int = TRUE, pval = TRUE, pval.size = 3,
      risk.table = TRUE, fontsize = 3,
      legend.labs = c("present","absent"),
      legend.title = "",
      xlab = "Time post resection [months]",
      ylab = "Overall survival probability",
      conf.int.style = "step",
      # surv.median.line = "hv",
      palette = c("#E40046","grey"),
      risk.table.height = .25,
      ggtheme = theme_paper+theme(plot.title = element_text(size = 12,hjust = 0.5, face = "bold.italic")),
      risk.table.col = "strata",
      risk.table.title="",
      risk.table.y.text.col = T, # colour risk table text annotations.
      risk.table.y.text = FALSE
    )
    return(pt)
}

f_plot_PCoA <- function(meta_df, mat, method = "bray", threshold_for_prevalence = 0, prevalence_threshold = 0.05, point_alpha = 0.75) {
  # Takes a metadata dataframe, a species relative abundance matrix and computes a PCoA and returns a ggplot object.
  # Calls the f_compute PCoA function for computation

  stopifnot(all(c("Sample_ID", "Group") %in% colnames(meta_df)))
  pcoa_list <- f_compute_PCoA(meta_df, mat, method, threshold_for_prevalence, prevalence_threshold)
  x_lab <- paste0("PCoA1 [", pcoa_list$var_expl_df[1, 1], "%]")
  y_lab <- paste0("PCoA2 [", pcoa_list$var_expl_df[1, 2], "%]")
  z_lab <- paste0("PCoA3 [", pcoa_list$var_expl_df[1, 3], "%]")
  asp_ratio <- pcoa_list$var_expl_df$`PCo2[%]` / pcoa_list$var_expl_df$`PCo1[%]`

  pt <- pcoa_list$PCO_res %>%
    ggplot(aes(x = PCoA1, y = PCoA2, fill = Group)) +
    geom_point(size = 3, alpha = point_alpha, color = "black", pch = 21) +
    xlab(x_lab) +
    ylab(y_lab) +
    stat_ellipse(show.legend = F, aes(color = Group)) +
    theme_paper +
    theme(aspect.ratio = asp_ratio)

  return(pt)
}

f_compute_PCoA <- function(meta_df, mat, method = "bray", threshold_for_prevalence = 0, prevalence_threshold = 0.05) {
  # Takes a metadata dataframe, a species relative abundance matrix and computes a PCoA
  # Filters rel. abundance matrix to keep only feature with at least prevalence_threshold prevalence
  # A feature is considered "prevalent" in a sample if its relative abundance is above threshold_for_prevalence

  stopifnot(all(c("Sample_ID", "Group") %in% colnames(meta_df)))
  mat_clean <- mat[, meta_df$Sample_ID]

  # filter matrix to keep only features with at least 5% prevalence
  prev <- rowSums(mat_clean > threshold_for_prevalence) / ncol(mat_clean)
  relAB_sel <- mat_clean[prev >= prevalence_threshold, ]
  message(nrow(relAB_sel), " out of ", nrow(mat_clean), " features passed prevalence cutoff")

  # remove empty columns
  if (method == "bray") {
    relAB_sel <- relAB_sel[, colSums(relAB_sel) > 0]
  }
  # Compute Bray-Curtis distances
  dist <- vegan::vegdist(x = t(relAB_sel), method = method)
  pco <- labdsv::pco(dis = dist, k = 2)
  res <- as_tibble(pco$points, rownames = "Sample_ID")
  colnames(res)[2:ncol(res)] <- paste0("PCoA", 2:ncol(res) - 1)
  
  res <- res %>% left_join(., meta_df %>% dplyr::select(Group, Sample_ID))
  #* Calclualte proportion of variance explained
  var_expl <- data.frame(matrix(ncol = 3, nrow = 1))
  for (i in seq(1, 3)) {
    var_expl[1, i] <- round((pco$eig[i] / sum(pco$eig)) * 100, 1)
  }
  colnames(var_expl) <- paste0("PCo", seq(1:ncol(var_expl)), "[%]")

  # set.seed(1)
  # permanova_res <- ecole::permanova_pairwise(
  #   dist,
  #   as.character(meta_df$Group),
  #   permutations = 999,
  #   method = "bray",
  #   padj = "fdr"
  # )
  x_lab <- paste0("PCoA1 [", var_expl[1, 1], "%]")
  y_lab <- paste0("PCoA2 [", var_expl[1, 2], "%]")
  z_lab <- paste0("PCoA3 [", var_expl[1, 3], "%]")
  asp_ratio <- var_expl$`PCo2[%]` / var_expl$`PCo1[%]`


  return(list(PCO_res = res, var_expl_df = var_expl,x_lab = x_lab,y_lab = y_lab,asp_ratio = asp_ratio))
}

f_fetch_ncbi_taxonomy <- function(tax_names) {
  #takes a vector of taxonomic names (e.g. c("Escherichia","Fusobacterium")) and queries NCBI to get full taxonomic ranks

  require(rentrez)
  require(xml2)
  require(progress)

  message("Fetching ",length(tax_names), " IDs from NCBI")

  # Initialize result_df and progress bar
  result_df <- tibble()
  pb <- progress_bar$new(format = "[:bar] :percent ETA: :eta", total = length(tax_names))
  
  max_retries <- 3    
  for (tax in tax_names) {  
    #message("\n",tax,"\n")
    success <- FALSE
    retries <- 0
    
    while (!success && retries < max_retries) {
      tryCatch({
        tax_record <- entrez_search(db = "taxonomy", term = paste0(tax, " AND (Bacteria[Organism] OR Archaea[Organism])"))
        
        if (tax_record$count > 0) {
          tax_id <- tax_record$ids[1]
          tax_fetch <- entrez_fetch(db = "taxonomy", id = tax_id, rettype = "xml")
          
          xml_doc <- read_xml(tax_fetch)
          lineage_info <- xml_find_all(xml_doc, "//LineageEx/Taxon")
          
          tax_levels <- tibble(rank=character(),scientific_name=character())          
          for (i in lineage_info) {
            scientific_name <- xml_text(xml_find_first(i, "./ScientificName"))
            rank <- xml_text(xml_find_first(i, "./Rank"))
            tax_levels <- add_row(tax_levels, rank = rank, scientific_name = scientific_name)
          }
          
          tax_levels <- add_row(tax_levels, rank = "query_tax", scientific_name = tax)
          result_df <- bind_rows(result_df, pivot_wider(tax_levels %>% filter(str_detect(rank,"phylum|class|order|family|genus|species|query_tax")), names_from = rank, values_from = scientific_name))
        } else {
          result_df <- bind_rows(result_df, tibble(query_tax = tax))
        }
        
        success <- TRUE
      }, error = function(e) {
        retries <- retries + 1
        Sys.sleep(1)
      })
    }
    
    if (!success) {
      result_df <- bind_rows(result_df, tibble(query_tax = tax))
    }
    
    Sys.sleep(0.5)
    pb$tick()
  }
  
  return(result_df)
}

f_rescale_effect_sizes <- function(mat) {
  # For heatmap plotting -> rescales effect size estimates  
  # Rescale based on 0.95 quantile (to be less sensitive to outliers)
  scale_factor <- quantile(abs(na.omit(mat)), 0.95)

  # Ensure values lie within [-1, 1]
  rescaled <- pmin(pmax(mat[,,drop=F] / scale_factor, -1), 1)
  return(rescaled)
}
f_rescale_by_featCat <- function(mat) {
  # Applies rescale_effect_sizes function on bacterial features and shannon/richnes/tot bact reads seperatedly
  
  # Identify diversity/richness columns (modify if names differ)
  diversity_cols <- grep("Shannon|Richness", colnames(mat), value = TRUE)
  bacteria_cols <- setdiff(colnames(mat), diversity_cols)
  
  # Apply f_rescale_effect_sizes separately
  if (length(diversity_cols) > 0) {
    mat[, diversity_cols] <- f_rescale_effect_sizes(mat[, diversity_cols, drop = FALSE])
  }
  
  if (length(bacteria_cols) > 0) {
    mat[, bacteria_cols] <- f_rescale_effect_sizes(mat[, bacteria_cols, drop = FALSE])
  }
  
  return(mat)
}

f_rescale_by_category_and_featCat <- function(mat) {
  # Applies rescale_effect_sizes function on bacterial features and shannon/richnes/tot bact reads seperatedly
  # Also does it seperately for every meta-category (e.g. age_group,CRC_type) etc


  diversity_cols <- grep("Shannon|Richness", colnames(mat), value = TRUE)
  bacteria_cols <- setdiff(colnames(mat), diversity_cols)
  
  # Unique categories (assuming row names represent categories)
  categories <- unique(rownames(mat))
  
  # Initialize new matrix
  rescaled_mat <- mat
  
  # Apply per-category rescaling
  for (cat in categories) {
    cat_rows <- which(rownames(mat) == cat)
    
    if (length(diversity_cols) > 0) {
      rescaled_mat[cat_rows, diversity_cols] <- f_rescale_effect_sizes(mat[cat_rows, diversity_cols, drop = FALSE])
    }
    
    if (length(bacteria_cols) > 0) {
      rescaled_mat[cat_rows, bacteria_cols] <- f_rescale_effect_sizes(mat[cat_rows, bacteria_cols, drop = FALSE])
    }
  }
  
  return(rescaled_mat)
}




f_prepare_boxplot_plot_df <- function(tax,clin_feature,relAB_mat,meta_df){        
    # Takes metadata and rel. abundance matrix. 
    # Generates a dataframe for a given taxon and a given clinical continuous parameter that can be used for plotting. 
    idx <- which(str_detect(rownames(relAB_mat),tax))
    stopifnot(length(idx) == 1)
    plot_df <-
        relAB_mat[idx, , drop = F] %>%
        as_tibble(rownames = "bac") %>%
        gather(-bac, key = "Sample_ID", value = "rel") %>%
        left_join(., meta_df %>% transmute(Sample_ID, clin_feat := !!as.symbol(clin_feature))) %>%
        filter(!is.na(clin_feat)) %>% 
        mutate(isPrev = ifelse(rel > 0,"Present","Absent")) %>% 
        mutate(Group = as_factor(isPrev))
    
    # add sample numbers
    plot_df <- 
      left_join(plot_df, 
      plot_df %>% dplyr::select(isPrev, Sample_ID) %>%
        group_by(isPrev) %>%
        summarise(N = n())) %>%
      mutate(bac_lab = paste0(isPrev, "\n(N=", N, ")"))
    
    return(plot_df)
}

f_prepare_barplot_plot_df <- function(tax, clin_feature, relAB_mat, meta_df) {
  # Takes metadata and rel. abundance matrix.
  # Generates a dataframe for a given taxon and a given clinical categorical parameter that can be used for plotting.
  # Computes Fisher's exact test for the given taxon prevalence and clinical feature.

  idx <- which(str_detect(rownames(relAB_mat), tax))
  stopifnot(length(idx) == 1)
  plot_df <-
    relAB_mat[idx, , drop = F] %>%
    as_tibble(rownames = "bac") %>%
    gather(-bac, key = "Sample_ID", value = "rel") %>%
    left_join(., meta_df %>% transmute(Sample_ID, clin_feat := !!as.symbol(clin_feature))) %>%
    filter(!is.na(clin_feat)) %>%
    mutate(isPrev = ifelse(rel > 0, 1, 0))

  # Add sample numbers
  plot_df <-
    plot_df %>%
    left_join(plot_df %>%
      dplyr::select(clin_feat, Sample_ID) %>%
      group_by(clin_feat) %>%
      summarise(N = n())) %>%
    mutate(clin_feat_lab = paste0(clin_feat, "\n(N=", N, ")"))

  # Compute Fisher's exact test
  tables <- with(plot_df, table(bac, clin_feat_lab, isPrev))
  fisher_res <- apply(tables, 1, function(t) {
    tbl <- matrix(t, ncol = 2, byrow = TRUE)
    return(fisher.test(tbl)$p.value)
  })
  
  # Compute prevalence of the taxon per clinical category
  bar_df <-
    plot_df %>%
    group_by(clin_feat, isPrev, N, clin_feat_lab) %>%
    summarise(n_category = n()) %>%
    mutate(n_category_perc = n_category / N) %>%
    filter(isPrev == 1) %>%
    mutate(n_category_perc = n_category_perc * 100) %>%
    mutate(p.val_fisher = as.numeric(fisher_res))

  # If there are samples with one clinical condition, manually add the second one and set it to 0
  if (nrow(bar_df) == 1) {
    missing_feat <- unique(plot_df$clin_feat)[!(unique(plot_df$clin_feat) %in% bar_df$clin_feat)]
    bar_df <- bind_rows(
      bar_df,
      tibble(
        clin_feat = missing_feat,
        isPrev = 1,
        N = plot_df %>% filter(clin_feat == missing_feat) %>% nrow(),
        n_category = 0,
        p.val_fisher = as.numeric(fisher_res),
        n_category_perc = 0
      ) %>%
        mutate(clin_feat_lab = paste0(clin_feat, "\n(N=", N, ")"))
    )
  }
  
  return(bar_df %>% mutate(clin_feat_lab = as_factor(clin_feat_lab)))
}

f_create_upper_triangle_matrix <- function(named_vector,condition_levels) {
  # takes a nemd vector with comparisons and returns a matrix with the comparisons in the upper triangle
  # vector must be named and comparisons separated by "_vs_"
  
  # Extracting group names
  groups <- unique(unlist(strsplit(names(named_vector), "_vs_")))
  # Creating an empty matrix
  p_matrix <- matrix(NA, nrow = length(groups), ncol = length(groups), dimnames = list(groups, groups))
  # Populating the matrix
  for (name in names(named_vector)) {
    parts <- unlist(strsplit(name, "_vs_"))
    p_matrix[parts[1], parts[2]] <- named_vector[name]
    p_matrix[parts[2], parts[1]] <- named_vector[name] # for symmetry
  }
  p_matrix <- p_matrix[condition_levels, condition_levels]
  p_matrix[lower.tri(p_matrix, diag = FALSE)] <- NA
  return(p_matrix)
}

f_plot_signif_matrix <- function(upper_tri_matrix, condition_levels = NULL, q_cutoffs = c(0.001, 0.01, 0.1)) {
  # takes a matrix with correlation values and returns a heatmap colored by significane level
  # q_cutoffs: thresholds for ***, **, * (default keeps the historical FDR 0.1 display)
  stopifnot(length(q_cutoffs) == 3)

  if (is.null(condition_levels)) {
    condition_levels <- rownames(upper_tri_matrix)
  }
  sig_df <-
    upper_tri_matrix %>%
    as_tibble(rownames = "condition1") %>%
    gather(-condition1, key = "condition2", value = value) %>%
    mutate(
      condition1 = factor(condition1, levels = (condition_levels)),
      condition2 = factor(condition2, levels = rev(condition_levels))
    ) %>%
    mutate(p_sym = p_to_symbol(value, cutoffs = q_cutoffs))
  
  # define p-value legend (derived from q_cutoffs so labels always match the symbols)
  p_val_legend <- c(
    "***" = paste0("q<", q_cutoffs[1]),
    "**" = paste0("q<", q_cutoffs[2]),
    "*" = paste0("q<", q_cutoffs[3]),
    "n.s." = paste0("q>=", q_cutoffs[3])
  )
  p_val_colors <- c(
    "***" = "black",
    "**" = "#666666", # dark gray
    "*" = "#AAAAAA", # light gray
    "n.s." = "white"
  )  
  pt_sig_matrix <-
    sig_df %>%
    ggplot(aes(x = condition1, y = condition2)) +
    theme_paper +
    geom_tile(data = subset(sig_df, condition1 == condition2), color = NA, fill = NA) +
    geom_tile(data = subset(sig_df, !(is.na(p_sym))), aes(fill = p_sym), color = "black", size = 0.5) +
    scale_fill_manual(
      values = p_val_colors, breaks = names(p_val_legend),
      labels = p_val_legend,
      limits = names(p_val_legend), na.value = "white"
    )+
    scale_x_discrete(position = "bottom", expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    geom_abline(slope = -1, intercept = length(condition_levels)+1, size = 0.75) +
    theme(
      axis.text.x = element_text(angle = 0, vjust = 1, hjust = 0.5, size = 8),
      axis.text.y = element_text(angle = 0, vjust = 0.5, hjust = 1, size = 8),
      axis.title.x = element_blank(),
      axis.title.y = element_blank(),
      legend.position = c(0.9, 1), legend.justification = c(1, 1),      
      legend.text = element_text(size = 6), # Adjust legend text size
      legend.title = element_blank(), # Adjust legend title size
      legend.key.size = unit(0.3, "cm")
    )     
  return(pt_sig_matrix)
}

f_simple_heatmap <- function(hmap_mat, mat_p, mat_p_adj, fdr_threshold = 0.2, p_threshold = 0.05,leg_title = NULL,
cluster_rows = F,cluster_columns = F,presorted_rownames = F,presorted_colnames = F,column_names_rot = 45,
show_row_dend = F, show_column_dend = F, cell_size_mm = NULL) {
  # Generates a complex heatmap and indicates significant p-values and fdr-significant pvalues 

  require(ComplexHeatmap)
  require(circlize)

  stopifnot(rownames(hmap_mat) == rownames(mat_p))
  stopifnot(colnames(hmap_mat) == colnames(mat_p))
  stopifnot(rownames(hmap_mat) == rownames(mat_p_adj))
  stopifnot(colnames(hmap_mat) == colnames(mat_p_adj))

  if(is.null(leg_title)){
    leg_title <- "LegTitle"
  }  

  if(presorted_rownames){
    rNames <- rownames(hmap_mat)    
  }else{
    rNames <- sort(rownames(hmap_mat))
  }
  if(presorted_colnames){
    cNames <- colnames(hmap_mat)
  }else{
    cNames <- sort(colnames(hmap_mat))
  }
  
  hmap_mat <- hmap_mat[rNames, cNames]
  mat_p <- mat_p[rNames,cNames]
  mat_p_adj <- mat_p_adj[rNames,cNames]
  

  # If shannon, richness or total bacteria in heatmap, introduce column splot
  div_measures <- str_detect(
    colnames(hmap_mat),
    "annon|ichness|crc_score|CRC classifier score|CRC score|Total|total"
  )
  if(any(div_measures)){
    col_split <- ifelse(div_measures, rep(c("A"),ncol(hmap_mat)), rep(c("B"),ncol(hmap_mat)))
  } else {
    col_split <- rep(c("A"),ncol(hmap_mat))
  }
  col_split_levels <- unique(col_split) %>% sort()
  col_split <- factor(col_split, levels = col_split_levels)

  heatmap_width <- if (is.null(cell_size_mm)) {
    unit(1, "npc")
  } else {
    unit(ncol(hmap_mat) * cell_size_mm, "mm")
  }
  heatmap_height <- if (is.null(cell_size_mm)) {
    unit(1, "npc")
  } else {
    unit(nrow(hmap_mat) * cell_size_mm, "mm")
  }

  max_val <- max(round(abs(range(hmap_mat, na.rm = T))))
  col_range <- c(-max_val, 0, max_val)
  ##AA0827
  ##363B81
  color_mapping <- circlize::colorRamp2(col_range, c("#74BAD3", "white", "#EB472E"))
  colLabs <- as.expression(lapply(colnames(hmap_mat), function(a) bquote(bolditalic(.(a)))))
  rowLabs <- as.expression(lapply(rownames(hmap_mat), function(a) bquote(bold(.(a)))))

  lgd_main <- Legend(
    col_fun = color_mapping,
    title = leg_title,
    legend_height = unit(2.5, "cm"),
    direction = c("vertical"),
    border = NA
  )
  l2 <- Legend(labels = c(paste0("p<", p_threshold)), title = "", type = "points", pch = 20, legend_gp = gpar(col = 1), size = unit(1, "mm"), background = NA)
  l3 <- Legend(labels = c(paste0("q<", fdr_threshold)), title = "", type = "points", pch = 8, legend_gp = gpar(col = 1), size = unit(1, "mm"), background = NA)
  leg_combined <- packLegend(lgd_main, l2, l3, direction = "vertical")
  pt_HM <- ComplexHeatmap::Heatmap(
    # column_title = "Abundance of CRC associated genera by sample",
    hmap_mat,
    #  bottom_annotation = col_anno,
    #  top_annotation = bar_anno,
    cluster_rows = cluster_rows,
    cluster_columns = cluster_columns,
    show_row_dend = show_row_dend,
    show_column_dend = show_column_dend,
    column_dend_side = "top",
    col = color_mapping,
    column_labels = colLabs,    
    row_labels = rowLabs,
    
    # Col split
    column_split = col_split,
    column_title=NULL,
    cluster_column_slices = FALSE,  # prevents reordering of splits
    width = heatmap_width,
    height = heatmap_height,
    row_title=NULL,
    

    column_names_rot = column_names_rot, column_names_side = "bottom",
    show_column_names = T,
    row_names_gp = gpar(fontsize = 6),
    row_names_side = c("left"),
    column_names_gp = gpar(fontsize = 6),
    show_heatmap_legend = FALSE,
    border = T,
    #rect_gp = gpar(col = "darkgrey", lwd = 1),


    # if(!is.null(mat_p_adjusted) & !(is.null(mat_p))) {
    # Indicate p-values < 0.05 and p.val_adj < 0.001
    layer_fun = function(j, i, x, y, width, height, fill) {
      # Show border around significant tiles
      sig_lvls_fdr <- pindex(mat_p_adj, i, j)
      sig_lvls_p <- pindex(mat_p, i, j)
      l <- sig_lvls_fdr < fdr_threshold
      p <- (sig_lvls_p < p_threshold & sig_lvls_fdr >= fdr_threshold)
      if (any(l)) {
        grid.points(x[l], y[l], pch = 8, size = unit(1.5, "mm"))
      }
      if (any(p)) {
        grid.points(x[p], y[p], pch = 16, size = unit(1, "mm"))
      }
    }
    # }
  )
  return(draw(pt_HM, annotation_legend_list = leg_combined))
}


#*  A diagonally split version of GeomTile ----
# by [jan-glx](https://github.com/jan-glx), 
# based on ggplot2::GeomTile by the [ggplot2 authors](https://github.com/tidyverse/ggplot2/graphs/contributors)
draw_key_split_tile <- function(data, params, size) {
  
  data$width <- data$width %||% params$width %||% 1
  data$height <- data$height %||% params$height %||% 1
  data$frac<- data$frac %||% params$frac %||% 0.5
  data$width[is.na(data$width)] <- 1
  data$height[is.na(data$height)] <- 1
  data$frac[is.na(data$frac)] <- 0.5
  if (isTRUE(data$split)) {
    x <- c(0, 1, 0)
    y <- c(0, 1, 1)
  } else {
    x <- c(0, 1, 1)
    y <- c(0, 1, 0)
  }
  x <- 0.5 + (x-0.5) * data$width
  y <- 0.5 + (y-0.5) * data$height
  
  grid::polygonGrob(
    x = x,
    y = y,
    default.units = "npc",
    gp = grid::gpar(
      col = data$colour,
      fill = alpha(data$fill, data$alpha)
    )
  )
}
geom_split_tile <- function(mapping = NULL, data = NULL,
                            stat = "identity", position = "identity",
                            ...,
                            linejoin = "mitre",
                            na.rm = FALSE,
                            show.legend = NA,
                            inherit.aes = TRUE) {
  layer(
    data = data,
    mapping = mapping,
    stat = stat,
    geom = GeomSplitTile,
    position = position,
    show.legend = show.legend,
    inherit.aes = inherit.aes,
    params = rlang:::list2(
      linejoin = linejoin,
      na.rm = na.rm,
      ...
    )
  )
}
GeomSplitTile <- ggproto(
  "GeomSplitTile", GeomPolygon,
  extra_params = c("na.rm"),
  
  setup_data = function(data, params) {
    data$width <- data$width %||% params$width %||% resolution(data$x, FALSE)
    data$height <- data$height %||% params$height %||% resolution(data$y, FALSE)
    data$frac<- data$frac %||% params$frac %||% 0.5
    data$split <- as.factor(data$split %||% params$split %||% FALSE)
    
    K = 5
    n <- nrow(data)
    z <- pmin(data$frac, 0.5)*2
    zz <- pmin(1-data$frac, 0.5)*2
    
    new_data <- data.frame(
      x = rep(data$x, each=K) + rep(3-as.integer(data$split)*2, each=K) * as.vector(rbind(-1,  1, 1, zz, -z)) * rep(data$width / 2, each=K),
      y = rep(data$y, each=K) + rep(3-as.integer(data$split)*2, each=K) * as.vector(rbind(-1, -1, 1, z, -zz)) * rep(data$height / 2, each=K),
      group = rep(seq_len(n), each=K)
    )
    new_data <- cbind(new_data, data[rep(seq_len(n), each = K), setdiff(colnames(data), c("x", "y", "group")), drop = FALSE])
    new_data
  },
  
  default_aes = aes(fill = "grey20", colour = NA, linewidth = 0.1, linetype = 1,
                    alpha = NA, width = NA, height = NA, frac =0.5),
  
  required_aes = c("x", "y", "split"),
  
  draw_key = draw_key_split_tile
)
scale_split <- function(..., scale_name="scale_direction", palette = function(n) if(n>2) error(paste0(scale_name, " can handle at most 2 levels")) else c(FALSE, TRUE)) discrete_scale(aesthetics = "split", scale_name=scale_name, palette = palette, ... )


f_barplot_topN_relAB_bySample <- function(counts.list,
                                          meta.list,
                                          taxonomy_df,
                                          x="Sample_ID",
                                          wrap_by="list.names",
                                          topN=15,
                                          prop.label=TRUE,
                                          prop.label.color="black",
                                          bacSel_df=NULL,
                                          bact.counts=TRUE,
                                          rel.counts.input=FALSE,
                                          tax.level="genus"){
  #takes list of raw counts, computes relative abundances and extracts bacterial counts
  #plots barplot of top_N genera by overall relative abundance
  #accepts selection of bacteria (bac.sel) that will be plotted (independent of their rel. abundance)
  #tax.level is needed for matching with the provided gtdb taxonmy df in order to create the hsv color labels
  
  #taxonomy_df: dataframe with taxonomic information for the features in the counts.list (e.g. gtdb_taxonomy_df)
  # must have at least a column phylum and tax.level
  stopifnot(c("phylum",tax.level)%in%colnames(taxonomy_df))



  #stopifnot(c("Sample_ID","Method")%in%colnames(meta))
  stopifnot(!(is.null(names(counts.list))))
  #stopifnot(any(names(meta.list) %in% names(counts.list)))
  stopifnot(names(meta.list) == names(counts.list))
  
  ### From the raw_counts list, compute relative counts and select bacterial reads ###
  if(!isTRUE(rel.counts.input)){
    counts.rel.list <- list()
    bact.counts.df <- tibble(list.names=character(),Sample_ID=character(),bact.counts=double())
    for(i in seq(1,length(counts.list))){
      c.counts <- counts.list[[i]]
      c.counts.rel <- prop.table(c.counts[!(rownames(c.counts)=="Bacteria"),,drop=FALSE],2) 
      counts.rel.list[[i]] <- c.counts.rel
      names(counts.rel.list)[[i]] <- names(counts.list)[i]
      #add bacterial counts to tibble
      if("Bacteria"%in%rownames(c.counts)){
        bact.counts.df <- 
          bind_rows(bact.counts.df,
                    c.counts %>% 
                      as_tibble(rownames = "bac") %>% 
                      gather(-bac,key = "Sample_ID",value = "bact.counts") %>% 
                      filter(bac == "Bacteria") %>% 
                      select(-bac) %>% 
                      add_column(list.names=names(counts.list)[i]))
      }else{
        bact.counts <- "FALSE"
      }
    }  
  }else{
    counts.rel.list <- counts.list
  }
  
  #gather relative abundances from individual list elements into one dataframe for plotting
  res.df <- tibble()
  for(i in seq(1,length(counts.rel.list))){
    c.df <- as_tibble(counts.rel.list[[i]][,colnames(counts.rel.list[[i]])%in%meta.list[[i]]$Sample_ID,drop=F],rownames="bacteria") %>% 
      gather(key = "Sample_ID",value = "rel.count",-bacteria) %>% 
      #inner_join(.,meta %>% filter(Method == names(counts.list)[i]),by="Sample_ID") %>% 
      add_column(list.names = names(counts.rel.list)[i])
    res.df <- bind_rows(res.df,c.df)
  }  
  res.df
  
  #create meta.df by combining the supplied meta.lists
  meta.df <- bind_rows(meta.list,.id = "list.names")
  
  
  #select topN bacteria for plotting
  if(is.null(bacSel_df)){
    #Get top10 bacs by abundance over all tools
    bac.sel <- res.df %>% 
      group_by(bacteria) %>% 
      summarise(mean.rel.count = mean(rel.count)) %>% 
      arrange(desc(mean.rel.count)) %>% 
      top_n(.,n = topN,wt = mean.rel.count) %>% 
      pull(bacteria)
    
    plot.df <- res.df %>% 
      filter(bacteria %in% as.character(bac.sel) | bacteria == "not_resolved")
  }else{plot.df <- 
    res.df %>% 
    filter(bacteria %in% (bacSel_df %>% 
                             filter(bacteria != "other") %>% 
                             pull(bacteria) %>% as.character()))}
    

  ###Fix: "Other" does not get matched to the metadata!!!  
  plot.df <- 
    plot.df %>% 
    group_by(Sample_ID,list.names) %>% 
    summarise(sum = sum(rel.count)) %>% 
    mutate(rel.count = 1-sum) %>% 
    add_column(bacteria = "other") %>% 
    select(Sample_ID,list.names,rel.count,bacteria) %>% 
    bind_rows(plot.df,.) %>%
    inner_join(.,meta.df,by=c("Sample_ID","list.names")) %>% 
    mutate(Sample_ID = as.factor(Sample_ID))
  
  if(!(isFALSE(bact.counts))){
    plot.df <- 
      plot.df %>% 
      left_join(.,bact.counts.df)
  }
  

  if(is.null(bacSel_df)){
    #Calculate relative abundance by phylum and arrange by phylum
    byPhylum.df <-  
      plot.df %>% select(bacteria,rel.count) %>% 
      #left_join(gtdb_tax.df %>% select(phylum,!!as.symbol(tax.level)) %>% rename(bacteria = !!as.symbol(tax.level))) %>% 
      left_join(.,taxonomy_df %>% dplyr::select(phylum,!!as.symbol(tax.level)) %>% dplyr::rename(bacteria = !!as.symbol(tax.level)) %>% distinct()) %>% 
      mutate(!!as.symbol(tax.level) := bacteria) %>% #in case "phylum" is the current tax level
      relocate(phylum) %>% 
      group_by(phylum) %>% 
      mutate(phylum.rel.mean = mean(rel.count)) %>% 
      group_by(phylum,bacteria) %>% 
      mutate(phylum_bac.mean = mean(rel.count)) %>% 
      arrange(phylum.rel.mean,phylum_bac.mean) %>% 
      select(-rel.count) %>% 
      distinct() %>% 
      filter(!(bacteria %in% c("other","not_resolved")))
    byPhylum.df
    
    hsv_df <- f_create_hsv_colors(phylum_info_df = byPhylum.df)
    
    plot.df <- plot.df %>% left_join(.,hsv_df) %>% 
      relocate(hsv_color,phylum,bacteria) %>% 
      mutate(hsv_color = case_when(bacteria == "other"~"#F2F3F4",
                                   bacteria == "not_resolved"~"#DBD7D7",#A8A99E
                                   TRUE~hsv_color))
    
    #generate lavels for correct representation of phyla by abundance
    plot.df <- plot.df %>% mutate(bacteria = factor(bacteria, levels = c("not_resolved","other",hsv_df$bacteria)))
    
    #create named color vector and reorder the entries according to the levels of bacteria
    
    col_vec <- deframe(plot.df %>% select(bacteria,hsv_color) %>% distinct())
    col_vec <- col_vec[match(levels(plot.df$bacteria),names(col_vec))]}
  else{
    #if bacSelDF is provided: simply take provided factor levels and hsv_colors
    plot.df <- plot.df %>% left_join(.,bacSel_df) %>% 
      mutate(bacteria = factor(bacteria,levels = levels(bacSel_df$bacteria)))
    
    col_vec <- deframe(bacSel_df %>% select(bacteria,hsv_color))
    col_vec <- col_vec[match(levels(plot.df$bacteria),names(col_vec))]
  }
  
  c.plot <- plot.df %>% 
    ggplot(aes(x = !!as.symbol(x),y = rel.count*100,fill=bacteria))+
    geom_bar(stat="identity",position = "stack")+
    scale_y_continuous(limits = c(0,105),breaks = seq(0,105,10))+
    scale_fill_manual(values=col_vec,limits=force)+
    ggembl::theme_presentation()+
    theme(panel.spacing.x = unit(0, "lines"),
          axis.text.x = element_text(angle = 45,hjust = 0.99))+
    {if(isTRUE(prop.label))geom_text(aes(label = ifelse(rel.count > 0.02, round(rel.count*100,0), "")),
                                     size = 3, position = position_stack(vjust = 0.5),color=prop.label.color)}+
    ylab("Relative abundance [%]")+
    labs(fill=tax.level)
  c.plot
  #Add bacterial counts
  if(isTRUE(bact.counts)){
    c.plot <- 
      c.plot+
      geom_text(data = plot.df %>% select(!!as.symbol(x),!!as.symbol(wrap_by),list.names,bact.counts) %>% distinct(),
                aes(x = !!as.symbol(x),
                    #label = numform::f_thous(bact.counts,digits = -2), #1000 is written as 1K
                    #label = round(bact.counts,1),
                    label = formatC(bact.counts, format="f", big.mark=",", digits=0),
                    y = 101,
                    fill = NULL),size = 3,angle=90,vjust=0.5,hjust=0)
  }
  
  
  #Create facet grid when wrap_by is selected and/or length(unique(Method>0) and not selected as x-ticks)
  list.names.wrap <- (length(unique(plot.df$list.names))>1 & x!="list.names")
  wrap_by.wrap <- !(wrap_by=="list.names")
  if(list.names.wrap & wrap_by.wrap){
    c.plot <- 
      c.plot+facet_grid(as.formula(paste("list.names","~",wrap_by)),scales = "free_x", space = "free")
  }else if(list.names.wrap){
    c.plot <- 
      c.plot+facet_grid(.~list.names,scales = "free_x", space = "free")
  }else if(wrap_by.wrap){
    c.plot <- 
      c.plot+facet_grid(as.formula(paste(".~", wrap_by)),scales = "free_x", space = "free")
      #c.plot+facet_grid(as.formula(paste(wrap_by,"~.")),scales = "free_x", space = "free")
      #c.plot+facet_wrap(as.formula(paste0("~",wrap_by)))
  }
  c.plot
  
  
  return(c.plot)
}

f_create_hsv_colors <- function(phylum_info_df){
  #set.seed(420)
  #define ranges for saturation and brightness
  s.range <- c(0.2,0.8)
  v.range <- c(0.5,1)
  
  stopifnot("phylum" %in% colnames(phylum_info_df))
  
  #predefine phylum hue values; saturation and value (brightness) get assigned randomly 
  phylum_hue_values <- enframe(c("Fusobacteri*" = 1/360, ##FF0400
                                 "Actino_*" = 180/360, ##00FFFF
                                 "Bacteroidota" = 130/360,  ##00FF2B
                                 "Bacteroidetes" = 130/360, ##00FF2B
                                 
                                 "Firmicutes_*" = 250/350, ##2B00FF
                                 "Bacillota_*" = 250/350, ##2B00FF
                                 

                                 "Proteobacteria" = 301/360, ##FF00D5
                                 "Pseudomonadota" = 301/360, ##FF00D5
                                 # Clear orange, well separated from the 50/360 yellow used for other phyla.
                                 "Campylobacterota" = 25/360 )) %>% ##FF6A00
    rename(phylum = name,hue = value)
  
  #define h-range for all other phyla: 
  #other.h_range <- c(95/360,120/360)
  other.h_range <- c(50/360)
  

  hsv.df <- 
    phylum_info_df %>% 
    fuzzyjoin::regex_left_join(phylum_hue_values) %>% 
    #group_by(phylum) %>% 
    ungroup() %>% 
    #group_by(phylum.x) %>% 
    #mutate(n=n()) %>% 
    # mutate(sat = runif(nrow(.),min = min(s.range),max = max(s.range)),
    #        val = runif(nrow(.),min = min(v.range),max = max(v.range))) %>% 

    # mutate(val = pracma::linspace(x1=max(v.range),x2 = min(v.range),n = as.numeric(n()))) %>% 
    # ungroup() %>%          
    mutate(sat = runif(nrow(.),min = min(s.range),max = max(s.range))) %>%     
    # Keep Campylobacterota saturated so it stays orange rather than tan. Applied
    # after the single runif() draw, so all other taxa keep identical colours.
    mutate(sat = if_else(!is.na(phylum.y) & phylum.y == "Campylobacterota",
                         pmax(sat, 0.75), sat)) %>% 
    rename(phylum = phylum.x) %>% 
    select(-phylum.y) %>% 
    as.data.frame()
  
  #relocate the "NA" phyla such that they are all grouped next to each other in the barplot
  #witin each group, the phylum and bacteria are already ordered according to rel abundance
  hsv.df <- 
    hsv.df %>% 
    filter(!(is.na(hue))) %>% 
    bind_rows(hsv.df %>% filter(is.na(hue)),.)
  hsv.df  
  
  #add random h values for NA phyla:
  hsv.df$hue[is.na(hsv.df$hue)] <- runif(hsv.df %>% 
                                           filter(is.na(hue)) %>% 
                                           nrow(),
                                         min = min(other.h_range),
                                         max = max(other.h_range))
  
  #create v (brightness) values within every group of same hue-values (same phylum); create v as linspaced with highest abundant tax level as darkest
  #define brighness values depending on number of representatives for each phylum
  hsv.df <- 
    hsv.df %>% 
    group_by(hue) %>% 
    mutate(n=n()) %>% 
    ungroup()
  hsv.df$val <- NA
  for(i in unique(hsv.df$n)){
    if(i == 1){
      val_vec <- 0.75
    }else if(i == 2){
      val_vec <- c(0.75,0.5)
    }else if(i > 5){
      #create 1 vec from dark-> bright for all odd numbers
      val_vec1 <- pracma::linspace(x1=max(v.range),x2 = min(v.range),n = sum(seq(1,i)%%2==1))
      #create another vec with the even numbers in reverse order
      val_vec2 <- pracma::linspace(x2=max(v.range),x1 = min(v.range),n = sum(seq(1,i)%%2==0))
      val_vec <- rep(NA,i)
      c1 <- 1
      c2 <- 1
      for(k in seq(1,i)){
        if(k%%2==1){
          #for uneven numbers, take from vector 1
          val_vec[k] <- val_vec1[c1]
          c1 <- c1+1
        }else if(k%%2 == 0){
          #for even numbers, take from vector 2
          val_vec[k] <- val_vec2[c2]
          c2 <- c2+1
        }
      }
    }
    else{
      val_vec <- pracma::linspace(x1=max(v.range),x2 = min(v.range),n = i)
    }
    #Add to datafframe
    hsv.df$val[hsv.df$n == i] <- val_vec
  }
  
  
  #create named vector of bacteria with HSV
  col_vec <- c()
  for(i in seq(1:nrow(hsv.df))){
    col_vec[i] <- hsv(hsv.df[i,"hue"],hsv.df[i,"sat"],hsv.df[i,"val"])
  }
  hsv.df$hsv_color <- col_vec

  # Edit 240416: In some very rare cases (e.g. motus phylum annotation: Bacteria phulum [Proteobacteria/Firmicutes]), the regex_join matches both, Proteobacteria and Firmicutes.
  # To avoid duplicated HSV colors for this phylum manually remove the dublicated one (with warning)
  export_df <- hsv.df %>% distinct(phylum,bacteria,.keep_all = T) %>% dplyr::select(phylum,bacteria,hsv_color)
  if(nrow(export_df)<nrow(hsv.df)){
    warning("Ambiguous phylum annotation for at least 1 provided tax. Duplicates have been removed.")
  }

  return(export_df)
}
