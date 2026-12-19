# Heatmaps of pairwise edit distance between LINE RT domains, one per chromosome,
# with the CENH3/input log2 track on top.
# The centromere is defined automatically from the CENH3/input bigWig (10 kb bins).
# Run from /home/tello/centromere after rt_line_editdist.sh has finished

# load libraries
library(rtracklayer)
library(GenomicRanges)
library(ggplot2)
library(patchwork)

# no scientific notation in the output files (e.g. 89000000, not 8.9e+07)
options(scipen = 999)

# genome prefixes, same order and names as in the bash script
prefixes <- c("Han", "Ls")
# log2(CENH3/input) bigWig for each genome, same order as prefixes
bw_files <- c("chipseq/HaCENH3_vs_input.log2.bw",
              "chipseq/LsCENH3_vs_input.log2.bw")
# heatmap colours for each genome (dark = close pairs, white = distant pairs), same order as prefixes
# Han (sunflower): ochre yellow; Ls (lettuce): dark green
palettes <- list(c("#3a2600", "#b07d00", "#f0d27a", "#ffffff"),
                 c("#0b2e13", "#1e7a34", "#a8d5a2", "#ffffff"))

# centromere parameters
# bins with log2 >= cen_frac * maximum of their chromosome are "high"
cen_frac <- 0.25
# high bins closer than cen_gap bp are merged into one block
cen_gap <- 1e6

# centromere of every chromosome: the block of high bins that contains the bin with the maximum signal
find_cen <- function(bw, frac, gap) {
  # chromosome of every bin
  chr <- as.character(seqnames(bw))
  # maximum signal of every chromosome
  chr_max <- tapply(bw$score, chr, max, na.rm = TRUE)
  # bins above frac * maximum of their own chromosome
  hi <- bw[which(bw$score >= frac * chr_max[chr])]
  # merge high bins separated by less than gap
  blocks <- reduce(hi, min.gapwidth = gap)
  # index of the bin with the maximum signal on every chromosome
  i_max <- tapply(seq_along(bw), chr, function(ix) ix[which.max(bw$score[ix])])
  # keep only the block that contains the maximum bin
  subsetByOverlaps(blocks, bw[i_max])
}

# empty table that will collect the centromere coordinates of every chromosome
cen_tab <- data.frame()

# loop over genomes
for (k in seq_along(prefixes)) {
  # prefix of the current genome
  p <- prefixes[k]
  # read the log2(CENH3/input) bigWig of the current genome
  bw <- import(bw_files[k])
  # centromere blocks of the current genome
  cen_gr <- find_cen(bw, cen_frac, cen_gap)
  # save the centromeres as a BED file (0-based start)
  write.table(data.frame(as.character(seqnames(cen_gr)), start(cen_gr) - 1, end(cen_gr)),
              paste0("chipseq/", p, ".cen.from_bw.bed"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  # chromosome list written by the bash script
  chroms <- readLines(paste0("tmp/needle_", p, "/chroms.txt"))

  # loop over chromosomes
  for (c in chroms) {
    # distance table of this chromosome
    ed_file <- paste0("rt_line/", p, ".", c, ".editdist.tsv")
    # skip chromosomes without a table (fewer than 2 RT)
    if (!file.exists(ed_file)) next

    # read the distance table
    ed <- read.delim(ed_file)
    # numeric index of RT_a (RT12 -> 12), used as y axis
    ed$i <- as.integer(sub("RT", "", ed$RT_a))
    # numeric index of RT_b, used as x axis
    ed$j <- as.integer(sub("RT", "", ed$RT_b))

    # read the RTn -> coordinates correspondence
    map <- read.delim(paste0("rt_line/", p, ".", c, ".map.tsv"), header = FALSE, col.names = c("RT", "id"))
    # numeric index of each RT
    map$idx <- as.integer(sub("RT", "", map$RT))
    # start and end of each RT, taken from the header chrom:start-end(strand)
    map$start <- as.integer(sub(".*:([0-9]+)-.*", "\\1", map$id))
    map$end <- as.integer(sub(".*-([0-9]+)\\(.*", "\\1", map$id))

    # log2(CENH3/input) of the 10 kb bin where each RT falls
    rt_gr <- GRanges(c, IRanges(map$start, map$end))
    map$signal <- bw$score[findOverlaps(rt_gr, bw, select = "first")]

    # centromere of this chromosome
    cen_c <- cen_gr[seqnames(cen_gr) == c]
    # default: no centromere found
    cen_idx <- integer(0)

    if (length(cen_c) > 0) {
      # centromere start and end
      cs <- start(cen_c)
      ce <- end(cen_c)
      # RT overlapping the centromere
      cen_idx <- map$idx[map$end >= cs & map$start <= ce]
      # add this chromosome to the centromere table
      cen_tab <- rbind(cen_tab, data.frame(genome = p, chrom = c,
                                           cen_start = cs, cen_end = ce,
                                           cen_len_mb = round((ce - cs + 1) / 1e6, 2),
                                           max_log2 = round(max(bw$score[as.character(seqnames(bw)) == c], na.rm = TRUE), 3),
                                           n_rt_cen = length(cen_idx)))
    }

    # common x limits for the track and the heatmap
    xlim_rt <- c(0.5, max(map$idx) + 0.5)

    # track: log2(CENH3/input) at each RT
    trk <- ggplot(map, aes(x = idx, y = signal)) +
      geom_col(width = 1, fill = "grey20") +
      geom_hline(yintercept = 0, colour = "grey60") +
      scale_x_continuous(limits = xlim_rt, expand = c(0, 0)) +
      labs(title = paste(p, c, "- LINE RT"), x = NULL, y = "log2(CENH3/input)") +
      theme_minimal() +
      theme(panel.grid = element_blank(), axis.text.x = element_blank())

    # heatmap: x = RT_b, y = RT_a, colour = normalised edit distance
    hm <- ggplot(ed, aes(x = j, y = i, fill = norm_edit_dist)) +
      geom_tile() +
      # colour scale fixed between 0 and 1, so colours are comparable across chromosomes and genomes
      # genome colour scale: dark = close pairs, light from ~0.4, white at 1 = distant pairs
      scale_fill_gradientn(colours = palettes[[k]], values = c(0, 0.2, 0.4, 1), name = "edit distance\n(normalised)", limits = c(0, 1)) +
      scale_x_continuous(limits = xlim_rt, expand = c(0, 0)) +
      scale_y_reverse(expand = c(0, 0)) +
      labs(x = "RT (genomic order)", y = "RT (genomic order)") +
      theme_minimal() +
      theme(panel.grid = element_blank())

    # track on top, heatmap below
    plt <- trk / hm + plot_layout(heights = c(1, 4))

    # save the figure
    ggsave(paste0("rt_line/", p, ".", c, ".editdist.heatmap.cenh3.png"), plt, width = 8, height = 9, dpi = 300)
    # progress message
    message(p, " ", c, ": ", length(cen_idx), " RT in centromere")
  }
}

# save the centromere table, to check that every centromere looks sensible
write.table(cen_tab, "rt_line/centromeres_from_cenh3_bw.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
