# Author: Ming CHEN
# E-mail: chenm@big.ac.cn
# Date: 2026.8.24

# Put libraries here
library(ggplot2)

# Reading editing factor statistics.
factor_statistics <- read.table("Editing_Factor_Statistics.txt",
                                header = TRUE,
                                sep = "\t")

# The order of x-axis.
factor_statistics$Species <- factor(factor_statistics$Species,
                                    levels = c("Physcomitrium patens", "Pseudanomodon attenuatus", "Ceratodon purpureus",
                                               "Zea mays", "Hordeum vulgare", "Oryza sativa", "Macadamia integrifolia",
                                               "Glycine max", "Gossypium hirsutum", "Arabidopsis thaliana", "Brassica napus",
                                               "Brassica rapa", "Camellia sinensis", "Solanum lycopersicum", "Nicotiana benthamiana",
                                               "Nicotiana tomentosiformis", "Nicotiana sylvestris", "Nicotiana tabacum"
                                               ),
                                    labels = c("P. patens", "P. attenuatus", "C. purpureus",
                                               "Z. mays", "H. vulgare", "O. sativa", "M. integrifolia",
                                               "G. max", "G. hirsutum", "A. thaliana", "B. napus",
                                               "B. rapa", "C. sinensis", "S. lycopersicum", "N. benthamiana",
                                               "N. tomentosiformis", "N. sylvestris", "N. tabacum"
                                    ))

# The order of y-axis.
factor_statistics$Protein_Family <- factor(factor_statistics$Protein_Family,
                                           levels = c("Thioredoxin (TRX)", "Tetratricopeptide repeat (TPR) protein",
                                                      "RNA polymerase of the phage T3/T7 type (RPOT)", "Pentatricopeptide repeat (PPR) protein",
                                                      "Protoporphyrinogen oxidase (PPO)", "Porphobilinogen deaminase (PBGD)", "Purple acid phosphatase (PAP)",
                                                      "Organelle zinc finger (OZ)", "Others", "Organelle RNA recognition motif-containing (ORRM) protein",
                                                      "Mitochondrial transcription termination factor (mTERF)", "Multiple organellar RNA editing factor (MORF)",
                                                      "Lon protease", "Isoprenoid biosynthesis protein G (IspG)", "Homeodomain transcription factor (HD TF)",
                                                      "DEVH-box RNA helicase", "Chloroplast ribonucleoprotein (cpRNP)", "Adenosine deaminases acting on tRNA (ADAT)"
                                                      ),
                                           labels = c("TRX", "TPR", "RPOT", "PPR", "PPO", "PBGD", "PAP", "OZ", "Others",
                                                      "ORRM", "mTERF", "MORF", "LON", "IspG", "HD TF", "DEVH", "cpRNP",
                                                      "ADAT")
                                           )

ggplot(factor_statistics, aes(x = Species, y = Protein_Family)) +
  
  geom_point(aes(size = Editing_Factor_Counts,
                 color = Editing_Event_Counts),
             shape = 19,
             alpha = 0.85) +
  
  scale_size_continuous(name = "Factor Counts",
                        range = c(2, 8)
                        # breaks = log2(c(1, 20, 40, 60, 80, 100) + 1),
                        # labels = c(1, 20, 40, 60, 80, 100)
                        ) +
  
  scale_color_gradient(low = "#0000FF",
                      high = "#D00000",
                      trans = "log10",
                      name = "Event Counts") +
  
  theme_bw() +
  
  theme(panel.grid = element_blank(),
        # panel.border = element_blank(),
        
        axis.text.x = element_text(angle = 45, hjust = 1, face = "italic", size = 10),
        axis.text.y = element_text(size = 10)
        # panel.grid.major = element_line(color = "grey92", linetype = "dashed")
        ) +
  
  labs(x = "", y = "Protein family", title = "")