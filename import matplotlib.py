import matplotlib.pyplot as plt
import seaborn as sns

# Data for Chromosomes
chromosomes = ['2', '5', '1', '9', '4', '11', '6', '10', '12', '7']
percentages = [9.09, 7.06, 7.01, 6.76, 5.93, 5.59, 5.43, 5.30, 5.16, 4.73]

# Data for Genes
genes = ['Rims2', 'Dgki', 'Arhgap10', 'Ttn', 'Tasp1', 'Anks1b', 'Asph', 'Agtpbp1', 'Bai3', 'Ptk2']
counts = [40, 31, 28, 26, 26, 24, 24, 22, 21, 20]

# Set up the figure side-by-side
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6))

# Plot 1: Chromosomes
sns.barplot(x=percentages, y=chromosomes, ax=ax1, palette="viridis")
ax1.set_title('Top 10 Chromosomal Hotspots for circRNAs')
ax1.set_xlabel('Percentage (%)')
ax1.set_ylabel('Chromosome')

# Plot 2: Genes
sns.barplot(x=counts, y=genes, ax=ax2, palette="magma")
ax2.set_title('Top 10 Gene Hotspots for circRNAs')
ax2.set_xlabel('Count')
ax2.set_ylabel('Gene')

plt.tight_layout()
plt.show()