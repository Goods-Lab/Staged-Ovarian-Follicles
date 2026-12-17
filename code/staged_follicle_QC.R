library(dplyr)
library(ggplot2)

# load  &merge data files

df1 <- read.csv("03_staged_follicles_metadata.csv")
df2 <- read.csv("04_staged_follicles_picard.csv")
df3 <- read.csv("05_staged_follicles_STAR_stat.csv")

df1 <- df1 %>%
  filter(stage != "trans_to_primary" & stage != "trans_to_secondary" & stage != "unknown") %>%
  filter(sample_type == 'unknown')


merged_data <- df1 %>%
  left_join(df2, by = "sample_id", keep = FALSE) %>%
  left_join(df3, by = "sample_id", keep = FALSE)



# transform PCT bases to percent
merged_data <- merged_data %>%
  mutate(PCT_RIBOSOMAL_BASES = PCT_RIBOSOMAL_BASES*100, 
         PCT_MRNA_BASES = PCT_MRNA_BASES*100)

# plot histograms of percent rRNA and percent mRNA

ggplot(merged_data, aes(x=PCT_RIBOSOMAL_BASES)) +
  geom_histogram(binwidth = 1, fill = 'skyblue', color = 'black') +
  labs(title = "Histogram of % ribosomal RNA", x = 'Samples', y = "Frequency")

ggplot(merged_data, aes(x=PCT_MRNA_BASES)) +
  geom_histogram(binwidth = 1, fill = 'skyblue', color = 'black') +
  labs(title = "Histogram of % mRNA", x = 'Samples', y = "Frequency")

# Calculate the percent of samples with %rRNA below 40% and %mRNA above 50

percent_clean_samples <- merged_data %>%
  summarize(percentage = mean(PCT_RIBOSOMAL_BASES < 40 & PCT_MRNA_BASES > 50)*100)
paste("The % of samples with less than 40% ribosomal RNA and over 50% mRNA is:", percent_clean_samples)

# get rid of % from UMR column
merged_data$Uniquely.mapped.reads.. <- gsub("%", "", merged_data$Uniquely.mapped.reads..)
merged_data$Uniquely.mapped.reads.. <- as.numeric(merged_data$Uniquely.mapped.reads..)

# plot histogram of % UMR
ggplot(merged_data, aes(x=Uniquely.mapped.reads..)) +
  geom_histogram(binwidth = 1, fill = 'skyblue', color = 'black') +
  labs(title = "Histogram of Uniquely mapped reads (%)", x = 'Samples', y = "Frequency")

# plot histogram of input reads
ggplot(merged_data, aes(x= Number.of.input.reads)) +
  geom_histogram(fill = "skyblue", color = 'black') +
  labs (title = "Histogram of Number of input reads", x = "Samples", y = "Frequency")

# Calculate the percent of samples with % Uniquely mapped reads above 50

percent_unique_samples <- merged_data %>%
  summarize(percentage = mean(Uniquely.mapped.reads.. > 50)*100)
paste("The % of samples with more than 50% uniquely mapped reads is:", percent_unique_samples)

percent_good_samples <- merged_data %>%
  summarize(percentage = mean(Uniquely.mapped.reads.. > 50 & Number.of.input.reads > 10000000)*100)
paste("The % of samples with more than 50% uniquely mapped reads and over 10M input reads is:", percent_good_samples)

perfect_samples <- merged_data %>%
  summarize(percentage = mean(Uniquely.mapped.reads.. > 50 & Number.of.input.reads > 10000000 & PCT_RIBOSOMAL_BASES < 40 & PCT_MRNA_BASES > 50)*100)
paste("The % of samples left after all filters (rRNA <40%, mRNA >50%, UMR > 50%, input reads >10M) are applied is:", perfect_samples)

ideal_samples <- merged_data %>%
  summarize(percentage = mean(Number.of.input.reads >= 10000000 & PCT_RIBOSOMAL_BASES < 40 & PCT_MRNA_BASES > 50)*100)
paste("The % of samples left after three filters (rRNA <40%, mRNA >50%, UMR > 50%) are applied is:", ideal_samples)

# pre filtering samples/stage

sample_data <- merged_data %>%
  mutate(stage=factor(stage,levels=c("primordial", "primary", "trans_to_primary", "secondary", "trans_to_secondary", "unknown")))

ggplot(sample_data, aes(x=stage)) +
  geom_bar(fill = "skyblue", color = "black") +
  geom_text(
    aes(label = stat(count)),
    stat = "count",
    vjust = -0.5,
    color = "black",
    size = 3
  ) +
  labs(title = "Number of samples per follicle stage before filtering", x = "Follicle Stage", y = "Count")

#pre filtering rRNA and mRNA count per follicle stage

a <- ggplot(sample_data, aes(x=stage, y=PCT_RIBOSOMAL_BASES, fill=stage)) + 
  geom_violin(trim=FALSE) + #scale_fill_brewer(palette="Blues") +
  geom_jitter(shape=16, position=position_jitter(0.2),inherit.aes = TRUE) +
  geom_hline(yintercept = 40, linetype = "dashed", color = "red") +
  theme(axis.text.x = element_text(angle = 0, vjust = 0, hjust=0.5)) +
  labs(title = "rRNA% per follicle before filtering", y = "%rRNA")

b <- ggplot(sample_data, aes(x=stage, y=PCT_MRNA_BASES, fill=stage)) + 
  geom_violin(trim=FALSE) + #scale_fill_brewer(palette="Blues") +
  geom_jitter(shape=16, position=position_jitter(0.2),inherit.aes = TRUE) +
  geom_hline(yintercept = 50, linetype = "dashed", color = "red") +
  theme(axis.text.x = element_text(angle = 0, vjust = 0, hjust=0.5)) +
  labs(title = "mRNA% per follicle before filtering", y = "%mRNA")


# pre filtering uniquely mapped reads per follicle stage

c <- ggplot(sample_data, aes(x=stage, y=Number.of.input.reads, fill=stage)) +
  geom_violin(trim=FALSE)+ #scale_fill_brewer(paletter="Blues") +
  geom_jitter(shape=16, position=position_jitter(0.2),inherit.aes = TRUE) +
  geom_hline(yintercept = 8000000, linetype = "dashed", color = "red") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0, hjust=0.5)) +
  labs(title = "Total reads per follicle before filtering", y = "Uniquely mapped reads (%)")

plot <- plot_grid(a, b, c, nrow = 1)
plot

# filter data

filtered_data <- sample_data %>%
  filter(PCT_RIBOSOMAL_BASES <= 40 & PCT_MRNA_BASES >= 50 & Number.of.input.reads >= 8000000 & stage != "unknown")

filtered_data <- filtered_data %>%
  filter(sample_id != "D20_250010" & sample_id != "S176")

write.csv(filtered_data, 'Final_Metadata.csv')

# check that filter worked

d <- ggplot(filtered_data, aes(x=stage, y=PCT_RIBOSOMAL_BASES, fill=stage)) + 
  geom_violin(trim=FALSE) + #scale_fill_brewer(palette="Blues") +
  geom_jitter(shape=16, position=position_jitter(0.2),inherit.aes = TRUE) +
  geom_hline(yintercept = 40, linetype = "dashed", color = "red") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0, hjust=0.5)) +
  labs(title = "%rRNA per follicle stage after filtering", y = "%rRNA")

e <- ggplot(filtered_data, aes(x=stage, y=PCT_MRNA_BASES, fill=stage)) + 
  geom_violin(trim=FALSE) + #scale_fill_brewer(palette="Blues") +
  geom_jitter(shape=16, position=position_jitter(0.2),inherit.aes = TRUE) +
  geom_hline(yintercept = 50, linetype = "dashed", color = "red") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0, hjust=0.5)) +
  labs(title = "mRNA% per follicle stage after filtering", y = "%mRNA")

# pre filtering uniquely mapped reads per follicle stage

f <- ggplot(filtered_data, aes(x=stage, y=Number.of.input.reads, fill=stage)) +
  geom_violin(trim=FALSE)+ #scale_fill_brewer(paletter="Blues") +
  geom_jitter(shape=16, position=position_jitter(0.2),inherit.aes = TRUE) +
  geom_hline(yintercept = 50, linetype = "dashed", color = "red") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0, hjust=0.5)) +
  labs(title = "Total reads per follicle after filtering", y = "Uniquely mapped reads (%)")

plot_grid(d, e, f, nrow = 1)

# plot the number of follicles per stage left after filtering

ggplot(filtered_data, aes(x=stage)) +
  geom_bar(fill = "skyblue", color = "black") +
  geom_text(
    aes(label = stat(count)),
    stat = "count",
    vjust = -0.5,
    color = "black",
    size = 3
  ) +
  labs(title = "Number of samples per follicle stage after filtering", x = "Follicle Stage", y = "Count")

# calculate & print the number and percent reduction in samples per follicle stage

total_diff <- nrow(sample_data)-nrow(filtered_data)
og_stage_counts <- as.matrix(table(sample_data$stage))
new_stage_counts <- as.matrix(table(filtered_data$stage))
merge_counts <- cbind(og_stage_counts, new_stage_counts)
merge_counts <- cbind(merge_counts[,1]-merge_counts[,2])
counts <- as.table(merge_counts)
paste("The total number of samples removed is:", total_diff)
paste("The number of samples removed from each follicle stage is:")
print(counts)
