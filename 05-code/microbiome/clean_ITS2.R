library(dplyr)
library(readr)
library(stringr) # This package is great for removing text like "g__"

# 1. Load the tab-separated dataset
df <- read_tsv("02-processed/microbiome/ITS2_taxa.txt")

# ---- Process ITS2 data, FUNGI ONLY ----

# 2. Filter for fungi, create the Taxa column, and combine
taxa_df <- df %>%
  filter(Kingdom == "k__Fungi") %>%
  
  # 3. Create the new custom Taxa column
  mutate(
    Taxa = case_when(
      # Condition 1: If Genus is NOT NA, use the Genus name and remove "g__"
      !is.na(Genus) ~ str_remove(Genus, "^g__"),
      
      # Condition 2: If Genus IS NA, but Family is known, use Family without "f__" + "unclassified"
      is.na(Genus) & !is.na(Family) ~ paste(str_remove(Family, "^f__"), "unclassified"),
      
      # Condition 3 (Fallback): Just in case Family is ALSO NA, label it as Unclassified Fungi
      TRUE ~ "Unclassified Fungi" 
    )
  ) %>%
  
  # 4. Group by your new Taxa column (and higher levels if you want to keep them)
  # group_by(Kingdom, Phylum, Class, Order, Family, Taxa) %>%
  group_by(Taxa) %>%
  # 5. Sum the numeric read counts for the samples
  summarise(across(where(is.numeric), ~ sum(.x, na.rm = TRUE)), .groups = "drop")

# View the results
head(taxa_df %>% select(Taxa))

# Save the absolute abundance data to a CSV
write_csv(taxa_df, "02-processed/microbiome/ITS2_fungi_absolute_abundance.csv")

# Convert to relative abundance
taxa_relative_df <- taxa_df %>%
  # For every numeric column (your samples), divide each value by the total sum of that column
  # mutate(across(where(is.numeric), ~ .x / sum(.x, na.rm = TRUE)))
  # Note: The code above gives proportions (from 0 to 1). 
  # If you prefer percentages (from 0 to 100), use this instead:
  mutate(across(where(is.numeric), ~ (.x / sum(.x, na.rm = TRUE)) * 100))

# 3. Save the relative abundance data to a CSV
write_csv(taxa_relative_df, "02-processed/microbiome/ITS2_fungi_relative_abundance.csv")

# ---- Process ITS2 data, Do Not Filter yet ----
taxa_df <- df %>%
  mutate(
    Taxa = case_when(
      is.na(Kingdom) ~ "Unclassified Kingdom (NA)",
      
      # Condition 2: If Genus is NOT NA AND does NOT contain "Incertae_sedis", 
      # use the Genus name and remove "g__"
      !is.na(Genus) & !str_detect(Genus, "Incertae_sedis") ~ str_remove(Genus, "^g__"),
      
      # Condition 3: If Genus IS NA OR is "Incertae_sedis", but Family is known
      # (and Family is not Incertae_sedis), use Family without "f__" + "unclassified"
      (is.na(Genus) | str_detect(Genus, "Incertae_sedis")) & 
        !is.na(Family) & !str_detect(Family, "Incertae_sedis") ~ paste(str_remove(Family, "^f__"), "unclassified"),
      
      # Condition 4: If lower levels are NA/Incertae_sedis but we know it's Fungi
      Kingdom == "k__Fungi" ~ "Unclassified Fungi",
      
      # Condition 5: For other kingdoms, remove "k__" AND strip out the Incertae_sedis suffixes
      !is.na(Kingdom) ~ paste("Unclassified", str_remove_all(str_remove(Kingdom, "^k__"), "_kgd_Incertae_sedis|_Incertae_sedis")),
      
      TRUE ~ "Unclassified Taxa"
    )
  ) %>%
  group_by(Taxa) %>%
  summarise(across(where(is.numeric), ~ sum(.x, na.rm = TRUE)), .groups = "drop")

# View the results
head(taxa_df %>% select(Taxa))

# Save the absolute abundance data to a CSV
write_csv(taxa_df, "02-processed/microbiome/ITS2_all_taxa_raw_counts.csv")

# Convert to relative abundance
taxa_relative_df <- taxa_df %>%
  mutate(across(where(is.numeric), ~ (.x / sum(.x, na.rm = TRUE)) * 100))

# 3. Save the relative abundance data to a CSV
write_csv(taxa_relative_df, "02-processed/microbiome/ITS2_all_taxa_relative_abundance.csv")