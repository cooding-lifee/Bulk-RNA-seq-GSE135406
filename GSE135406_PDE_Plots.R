#Setting the directory
getwd()
setwd("/Users/anikdas/MYSPACE/RStudio/MS_Thesis/RNA-seq")

#loading the libraries
library(dplyr)
library(ggplot2)
library(tidyverse)
library(GEOquery)


#loading the data
mouse_data <- read.csv("GSE135406_Fpkm_expression_values_of_all_RNA-seq_samples-Mouse.csv")
zebrafish_data <- read.csv("GSE135406_Fpkm_expression_values_of_all_RNA-seq_samples-Zebrafish.csv")


#loading the metadata
options(timeout = 600) #Allowing the download to take up to 600 seconds before terminating the connection
gse_list <- getGEO("GSE135406", GSEMatrix = TRUE)

class(gse_list)
names(gse_list) #the list "gse_list" contains 2 matrices

mouse_metadata <- pData(gse_list[[1]])
zebrafish_metadata <- pData(gse_list[[2]])

# Modifying the mouse metadata as per analysis requirements (basically making it smaller and more clear)
mouse_metadata.modified <- mouse_metadata[1:48,]%>%
  select(c(1,12,13,14))%>%
  rename(condition = characteristics_ch1.2, time = characteristics_ch1.4,
         population = characteristics_ch1.3)%>%
  mutate(time = gsub("time: ","",time),
         condition = gsub("condition: ","", condition) )%>%
  mutate(time = gsub("P60", "Control", time),
         population = gsub("cell population of facs sorting: ","",population))

# Modifying the zebrafish metadata as per analysis requirements
zebrafish_metadata.modified <- zebrafish_metadata[1:57,] %>%
  select(c(1,12,13,14)) %>%
  rename( condition = characteristics_ch1.2, time = characteristics_ch1.4,
          population = characteristics_ch1.3)%>%
  mutate(time = gsub("time: ","",time), 
         condition = gsub("condition: ","",condition))%>%
  mutate(time = gsub("Adult","Control", time),
         population = gsub("cell population of facs sorting: ","",population))%>%
  mutate(condition = if_else(title %in% c("zfRNAadtP00R1","zfRNAadtP00R2",
                                          "zfRNAadtN00R1","zfRNAadtN00R2"),
                             "Control for NMDA treatment", condition))%>%
  mutate(condition = if_else(title %in% c("zfRNAldP00R1","zfRNAldP00R2",
                                          "zfRNAldN00R1","zfRNAldN00R2"), 
                             "Control for light damage", condition))


#Reshaping mouse_data
mouse_data.long <- mouse_data%>%
  gather(key = "Samples", value = "FPKM", -Gene.symbol, -Gene.ID)

#Reshaping zebrafish_data
zebrafish_data.long <- zebrafish_data %>%
  gather(key = "Samples", value = "FPKM", -Gene.symbol, -Gene.ID)


#joining the dataframes = data.long + metadata.modified

#MOUSE
mouse_data.long <- mouse_data.long%>%
  left_join(.,mouse_metadata.modified, by = c("Samples" = "title"))

#ZEBRAFISH
zebrafish_data.long <- zebrafish_data.long%>%
  left_join(.,zebrafish_metadata.modified, by = c("Samples" = "title"))



#*******************ONLY FPKM ZEBRAFISH***************
# Light damage
#	Control for light damage
# NMDA treatment
#Control for NMDA treatment

library(ggnewscale)
custom_order_zf_ld <- c("Ctrl", "4hr", "10hr", "20hr", "36hr")

genes_of_interest <- c("PDE2A", "pde4cb", "pde10a","pde11a")

# Summarise data for mean and SEM
summary_data <- zebrafish_data.long %>%
  filter(
    Gene.symbol %in% genes_of_interest,
    condition %in% c("Light damage", "Control for light damage")
  ) %>%
  mutate(time = recode(time, "Control" = "Ctrl")) %>%
  group_by(Gene.symbol, time, condition, population) %>%
  summarise(
    mean_FPKM = mean(FPKM, na.rm = TRUE),
    SEM = sd(FPKM, na.rm = TRUE) / sqrt(sum(!is.na(FPKM))),
    .groups = "drop"
  )

# Plot
zebrafish_data.long %>%
  filter(
    Gene.symbol %in% genes_of_interest,
    condition %in% c("Light damage", "Control for light damage")
  ) %>%
  mutate(time = recode(time, "Control" = "Ctrl")) %>%
  ggplot(aes(
    x = factor(time, levels = custom_order_zf_ld),
    y = FPKM,
    fill = population
  )) +
  
  # Bars showing mean expression
  stat_summary(
    fun = mean,
    geom = "col",
    position = position_dodge(width = 0.8),
    width = 0.7,
    colour = "black",
    linewidth = 0.4
  ) +
  
  

  # Bars
  scale_fill_manual(
    values = c("GFP+" = "green", "GFP-" = "white")
  ) +
  
  # Start a new fill scale for individual points
  ggnewscale::new_scale_fill() +
  
  # Individual points
  geom_jitter(
    aes(group = population, fill = population),
    position = position_jitterdodge(
      jitter.width = 0.12,
      dodge.width = 0.8
    ),
    shape = 21,
    colour = "black",
    stroke = 0.8,
    size = 1.3,
    alpha = 0.9,
    show.legend = FALSE
  ) +
  
  scale_fill_manual(
    values = c("GFP+" = "black", "GFP-" = "white")
  ) +
  
  facet_wrap(
    ~factor(Gene.symbol, levels = genes_of_interest),
    scales = "free_y"
  ) +
  
  theme_classic() +
  
  labs(
    x = "Timepoint",
    y = "Mean FPKM",
    fill = "Cell type",
    colour = "population",
    title = "PDE Expression in Zebrafish Retina after Light Injury"
  )



#*******************ONLY FPKM MOUSE***************
# Light damage
#	Control for light damage
# NMDA treatment
#Control for NMDA treatment

library(ggnewscale)
custom_order_zf_ld <- c("Ctrl","3hr", "6hr", "12hr", "36hr", "48hr")

genes_of_interest <- c("Prkg1","Prkg2")

# Summarise data for mean and SEM
summary_data <- mouse_data.long %>%
  filter(
    Gene.symbol %in% genes_of_interest,
    condition %in% c("NMDA treatment", "Control for NMDA treatment")
  ) %>%
  mutate(time = recode(time, "Control" = "Ctrl")) %>%
  group_by(Gene.symbol, time, condition, population) %>%
  summarise(
    mean_FPKM = mean(FPKM, na.rm = TRUE),
    SEM = sd(FPKM, na.rm = TRUE) / sqrt(sum(!is.na(FPKM))),
    .groups = "drop"
  )

# Plot
mouse_data.long %>%
  filter(
    Gene.symbol %in% genes_of_interest,
    condition %in% c("NMDA treatment", "Control for NMDA treatment")
  ) %>%
  mutate(time = recode(time, "Control" = "Ctrl")) %>%
  ggplot(aes(
    x = factor(time, levels = custom_order_zf_ld),
    y = FPKM,
    fill = population
  )) +
  
  # Bars showing mean expression
  stat_summary(
    fun = mean,
    geom = "col",
    position = position_dodge(width = 0.8),
    width = 0.7,
    colour = "black",
    linewidth = 0.4
  ) +
  
  
  
  # Bars
  scale_fill_manual(
    values = c("GFP+" = "green", "GFP-" = "white")
  ) +
  
  # Start a new fill scale for individual points
  ggnewscale::new_scale_fill() +
  
  # Individual points
  geom_jitter(
    aes(group = population, fill = population),
    position = position_jitterdodge(
      jitter.width = 0.12,
      dodge.width = 0.8
    ),
    shape = 21,
    colour = "black",
    stroke = 0.8,
    size = 1.3,
    alpha = 0.9,
    show.legend = FALSE
  ) +
  
  scale_fill_manual(
    values = c("GFP+" = "black", "GFP-" = "white")
  ) +
  
  facet_wrap(
    ~factor(Gene.symbol, levels = genes_of_interest),
    scales = "free_y"
  ) +
  
  theme_classic() +
  
  labs(
    x = "Timepoint",
    y = "Mean FPKM",
    fill = "Cell type",
    colour = "population",
    title = "PKA Expression in Mouse Retina after NMDA Injury"
  )













