# De novo genome assembly using Illumina and Oxford Nanopore reads 

## Data 
This study used sequencing data from a single extraintestinal pathogenic Escherichia coli (ExPEC) isolate obtained from a respiratory tract infection. The data were generated using the Illumina and Oxford Nanopore MinION sequencing platforms:

- SRR12337263 (Illumina paired-end) 
- SRR12337262 (MinION) 

## Aim 
The aim of this study was to compare four genome assembly strategies and evaluate their impact on assembly contiguity and completeness:

1. Assembly using short reads with SPAdes (done during the class) 
2. Assembly using long reads with flye 
3. Refinement of assembly using long reads with flye 
4. Hybrid assembly using Unicycler

## 2. Summary of Nanopore read quality statistics

![Weighted histogram of read lengths](/results/WeightedHistogramReadlength.png)

*Figure 1. Weighted histogram of Nanopore read lengths.*

![Read length versus quality](/results/LengthvsQualityScatterPlot_dot.png)

*Figure 2. Relationship between Nanopore read length and quality.*

*Table 1.* Quality assessment result  

| Parameter | Result |
|---|---:|
| Total number of reads | 205,660 |
| Total bases (bp) | 255,089,626 |
| Mean read length | 1,240 |
| Median read length | 669 |
| Read N50 | 2,326 |
| Mean read quality | 9.1 |
| Median read quality | 9.5 |
| Reads above Q10 (%) | 35.8% |
| Reads above Q15 (%) | 0.0% |
| Reads above Q20 (%) | 0.0% |

Quality assessment of Nanopore sequencing data revealed relatively low read quality, with a mean Phred quality score of Q=9.1, corresponding to an estimated base-calling error probability of approximately 12%. 

Only 35.8% of all reads had a Phred quality score above Q10, while the percentage of reads exceeding Q15 and Q20 was 0.0%. These results indicate a relatively high sequencing error rate, which is characteristic of older generations of ONT sequencing technology, such as the one used to generate the data analyzed in this study. 

## 3. De novo assembly using Nanopore reads 

*Table 2.* Summary statistics of the Flye assembly.

| Assembly metric | Result |
|---|---:|
| Total assembly length (bp) | 5,218,007 |
| Number of fragments | 40 |
| Fragment N50 (bp) | 459,624 |
| Largest fragment (bp) | 1,263,486 |
| Number of scaffolds | 0 |
| Mean coverage | 46× |

## 4. Assessing the Nanopore assembly

```bash
busco -i assembly_spades/contigs.fasta \
      -o busco/illumina/ \
      -l enterobacterales_odb10 \
      -m genome \
      -f \
      --offline \
      --download_path ./busco_downloads
```

*Table 3.* Quality assessment of the Flye assembly

| Metric | Flye (Nanopore) |
|---|---:|
| **QUAST** | |
| Number of contigs | 40 |
| Total length (bp) | 5,218,007 |
| Largest contig (bp) | 1,263,486 |
| GC content (%) | 50.93 |
| N50 (bp) | 459,624 |
| L50 | 4 |
| N90 (bp) | 77,273 |
| L90 | 14 |
| **BUSCO** | |
| Complete BUSCOs (%) | 40.9% |
| Single-copy BUSCOs (%) | 40.7% |
| Duplicated BUSCOs (%) | 0.2% |
| Fragmented BUSCOs (%) | 33.9% |
| Missing BUSCOs (%) | 25.2% |
| Total BUSCO groups assessed | 440 |

Assembly quality cannot be evaluated using a single metric, as different metrics reflect different aspects of genome assembly, including contiguity, completeness, and accuracy. For example, N50 provides information about assembly contiguity, with higher values generally indicating a less fragmented assembly. However, a high N50 doesn't necessarily guarantee genome completeness by evaluating the presence of conserved single-copy genes. Therefore, multiple complementary metrics for a comprehesive assessment of assembly quality necessary. 

## 5. Assembly polishing with Illumina reads

Для этой части работы в качестве референсного генома мы взяли 
собранный на основе ридов нанопорового секвенирования геном. Для дальнейшего выравнивания ридов, полученных платформой Иллюмина, мы произвели индексирование собранного генома c использованием bwa index. 

Выравнивание проводили с помощью алгоритма BWA-MEM. Результат выравнивания был сохранен в отсортированном бинарном формате BAM. Индексация BAM файла произвели коммандой samtools index.
 
```bash
bwa mem -t 4 polished_flye/ref/flye_assembly.fasta \ 
    trimmed/SRR12337263_1.trimmed.fastq \
    trimmed/SRR12337263_2.trimmed.fastq \ 
    | samtools sort -@ 4 -o polished_flye/polished_alignment.sorted.bam
```

*Table 4.*  Illumina reads alignment statistics

| Metric | Value |
|---|---:|
| **SAMtools flagstat** | |
| Total number of reads | 951,472 |
| Primary reads | 951,052 |
| Secondary alignments | 0 |
| Supplementary alignments | 420 |
| Mapped reads | 946,518 |
| Mapped reads (%) | 99.48% |
| Properly paired reads | 944,510 |
| Properly paired reads (%) | 99.31% |
| Singletons (%) | 0.03% |
| **SAMtools coverage** | |
| Covered bases (bp) | 5,204,139  |
| Coverage (%) | 99.73% |
| Mean depth (×) | 22.01 |
| Mean base quality | 33.7 |
| Mean mapping quality | 58.6 |

```bash
awk -F'\t' '/^#/ { next } NF < 9 { next }
    {
    len=$3-$2+1
    total+=len
    covered+=$5
    depthsum+=$7 * len
    }
    END {
    printf "Total assembly length\t%.0f bp\n", total
    printf "Covered bases\t%.0f bp\n", covered
    printf "Uncovered bases\t%.0f bp\n", total - covered
    printf "Coverage (%%)\t%.2f%%\n", covered/total*100
    printf "Mean depth\t%.2fx\n", depthsum/total
    } ' ./polished_flye/polished_alignment.coverage.txt
``` 

The mean mapping quality was 58.6, indicating a high level of confidence in read placement within the assembly. Furthermore, the mean coverage was 22.01x, corresponding to an average of approximately 22 reads per position. 

## 5.1 Pilon running 

Для уточнения сборки генома, а именно повышения точности последовательности путем выявления и исправления замен оснований, вставой, делеций и других локальных ошибок сборки по выровненным ридам Illumina был использована утилита Pilon.

```bash
pilon --genome ref/flye_assembly.fasta --frags polished_alignment.sorted.bam --output polished --outdir .
```

## 5.2 Evaluation the polished asssembly

Оценку полноты сборки провели с помощью утилиты BUSCO, а непрерывность сборки утилитой QUAST.

```bash
busco -i pilon/polished.fasta -o ../busco/polished/ -l enterobacterales_odb10 -m genome --offline --download_path ../busco_downloads
```

```bash
quast ./pilon/polished.fasta -o ../quast/polished/ -t 4
```

*Table 5.* Quality assessment of the polished assembly generated by Pilon

| Metric | Flye (before polishing) | Flye (after polishing) |
|---|---:|---:|
| **QUAST** | | |
| Number of contigs | 40 | 40 |
| Total length (bp) | 5,218,007 | 5,225,504 |
| Largest contig (bp) | 1,263,486 | 1,265,290 |
| GC content (%) | 50.93 | 50.76 |
| N50 (bp) | 459,624 | 460,344 |
| L50 | 4 | 4 |
| N90 (bp) | 77,273 | 77,375 |
| L90 | 14 | 14 |
| **BUSCO** | | |
| Complete BUSCOs (%) | 40.9% | 94.5% |
| Single-copy BUSCOs (%) | 40.7% | 93.9% |
| Duplicated BUSCOs (%) | 0.2% | 0.7% |
| Fragmented BUSCOs (%) | 33.9% | 3.9% |
| Missing BUSCOs (%) | 25.2% | 1.6% |
| Total BUSCO groups assessed | 440 | 440 |

The BUSCO results indicate that polishing substantially improved genome assembly completeness. The proportion of complete BUSCOs increased 2.31-fold, reaching 94.5%. Most complete BUSCOs were present in a single copy, while duplicated BUSCOs accounted for only 0.7%. The proportion of fragmented BUSCOs decreased approximately 9-fold, from 33.9% before polishing to 3.9% after polishing, while the proportion of missing BUSCOs decreased from 25.2% to 1.6%.

Illumina reads are aligned to the assembly to improve its accuracy, as earlier generations of Nanopore sequencing technology produced long reads with relatively high error rates. Consequently, the assembly may contain numerous local errors, such as insertions, deletions (indels), and single-nucleotide substitutions, which can compromise the reliability of downstream bioinformatics analyses, including variant calling and RNA-seq analysis.

## 6. Hybrid de novo assembly using Unicycler 

The hybrid assembly graph consists of several disconnected components. The largest component contains multiple branches and a small bubble-like structure. Several isolated linear segments and one circular component are also visible. The graph does not display a single fully circularized chromosome.

![vizualization of result](results/figures/hybrid_assembly_pic.jpg)

*Figure 3.Hybrid genome assembly graph generated by Unicycler and visualized using Bandage.*

*Table 6.* Quality assessment of the hybrid assembly generated by Unicycler

| Metric | Unicycler (Illumina + Nanopore) |
|---|---:|
| **QUAST** | |
| Number of contigs | 28 |
| Total length (bp) | 5,203,258 |
| Largest contig (bp) | 1,576,112 |
| GC content (%) | 50.68 |
| N50 (bp) | 1,321,690 |
| L50 | 2 |
| N90 (bp) | 441,468 |
| L90 | 5 |
| **BUSCO** | |
| Complete BUSCOs (%) | 100.0% |
| Single-copy BUSCOs (%) | 99.5% |
| Duplicated BUSCOs (%) | 0.5% |
| Fragmented BUSCOs (%) | 0.0% |
| Missing BUSCOs (%) | 0.0% |
| Total BUSCO groups assessed | 440 |

The hybrid assembly generated by Unicycler achieved 100% BUSCO completeness, matching the completeness of the SPAdes assembly. Of all expected BUSCOs, 99.5% were identified as single-copy and 0.5% as duplicated. No fragmented or missing BUSCOs were detected.

## 7. Genome annotation 

The hybrid assembly generated using Unicycler was selected for genome annotation because it achieved 100% BUSCO completeness, as did the SPAdes assembly. However, the Unicycler assembly exhibited the highest N50 and lowest L50 values among all four assemblies, indicating greater contiguity and reduced fragmentation.

*Table 7.* Summary of genome annotation performed using Prokka 

| Annotation feature | Number |
|---|---:|
| Predicted genes | 5033 |
| Coding sequences (CDS) | 4931 |
| Transfer RNA (tRNA) genes | 81 |
| Ribosomal RNA (rRNA) genes | 20 |
| Hypothetical proteins | 1216 |

A total of 1,216 coding sequences were annotated as hypothetical proteins, accounting for approximately 24.7% of all predicted coding sequences.

```bash
awk -F '\t' '$3 == "CDS"' PROKKA_12272026.gff | grep -icE 'antibiotic resistance|antimicrobial resistance|beta-lactamase|tetracycline resistance|aminoglycoside resistance|multidrug resistance'
```

Additionally, 20 putative antibiotic resistance genes were identified in the genome annotation. 

## 8. Comparison of all assembly strategies 

*Table 8.* Comparison of genome assembly quality metrics across four assembly strategies 

| Metric | SPAdes (Illumina) | Flye (Nanopore) | Flye + Pilon (Polished) | Unicycler (Hybrid) |
|---|---:|---:|---:|---:|
| **QUAST** | | | | |
| Number of contigs | 380 | 40 | 40 | 28 |
| Total length (bp) | 5,170,238 | 5,218,007 | 5,225,504 | 5,203,258 |
| Largest contig (bp) | 201,172 | 1,263,486 | 1,265,290 | 1,576,112 |
| GC content (%) | 50.64 | 50.93 | 50.76 | 50.68 |
| N50 (bp) | 70,503 | 459,624 | 460,344 | 1,321,690 |
| L50 | 24 | 4 | 4 | 2 |
| N90 (bp) | 17,049 | 77,273 | 77,375 | 441,468 |
| L90 | 76 | 14 | 14 | 5 |
| **BUSCO** | | | | |
| Complete BUSCOs (%) | 100.0% | 40.9 | 94.5 | 100.0 |
| Single-copy BUSCOs (%) | 99.5% | 40.7 | 93.9 | 99.5 |
| Duplicated BUSCOs (%) | 0.5% | 0.2 | 0.7 | 0.5 |
| Fragmented BUSCOs (%) | 0.0% | 33.9 | 3.9 | 0.0 |
| Missing BUSCOs (%) | 0.0% | 25.2 | 1.6 | 0.0 |
| Total BUSCO groups assessed | 440 | 440 | 440 | 440 |

The four assembly strategies were compared to evaluate how sequencing technology, read length, and sequencing depth influence genome assembly quality. The assemblies were assessed in terms of contiguity and completeness using QUAST and BUSCO, respectively.

Illumina sequencing produces short reads with a low error rate, whereas Oxford Nanopore sequencing generates much longer reads with a relatively higher error rate. These differences affect the ability of assembly algorithms to reconstruct genomic sequences, particularly in repetitive regions.

The SPAdes assembly consisted of 380 contigs, with an N50 of 70,503 bp and an L50 of 24. In contrast, the Flye assembly consisted of 40 contigs, with an N50 of 459,624 bp and an L50 of 4.

The observed differences in assembly contiguity may be explained by the limited ability of short reads to resolve repetitive regions in the SPAdes assembly. Repetitive sequences can substantially increase assembly fragmentation even when a high proportion of conserved single-copy orthologs is recovered. Longer reads are more likely to span repetitive regions and their unique flanking sequences, allowing more accurate repeat resolution and resulting in fewer contigs and a less fragmented assembly.

However, BUSCO analysis revealed lower completeness of the Flye assembly. This observation may be associated with high sequencing error rate of earlier generations of ONT. Following polishing with Pilon, BUSCO completeness changed from 40.9% to 94.5%, while the proportion of fragmented and missing BUSCOs decreased from 33.9% to 3.9% and from 25.2% to 1.6% respectively. At the same time, the number of contigs, N50, and L50 remain unchaned. These findings suggest that polishing with Pilon primarily corrected local sequencing errors using aligned Illumina reads, improving gene completeness without affecting assembly contiguity.

The hybrid assembly generated by Unicycler combined sequencing data obtained from both Illumina and Oxford Nanopore platforms. Compared with the other assembly strategies, the hybrid assembly exhibited the highest contiguity and achieved 100% BUSCO completeness. Although the SPAdes and Unicycler assemblies demonstrated identical BUSCO completeness, they differed considerably in contiguity metrics such as N50 and L50. The N50 value was considerably higher for Unicycler (1,321,690 bp) than for SPAdes (70,503 bp). A substantial difference was also observed in L50. The number of contigs required to account for at least 50% of the total assembly length was 24 for SPAdes and only two for Unicycler, indicating greater fragmentation of the SPAdes assembly.

The results demonstrate that genome assembly quality cannot be assessed using a single metric. N50, L50, and the number of contigs reflect assembly contiguity, while BUSCO evaluates gene completeness. However, high contiguity and completeness do not guarantee sequence accuracy or the absence of structural errors. Therefore, multiple complementary metrics are required.

Overall, the comparison of the four assembly strategies demonstrated that the hybrid assembly achived the highest contiguity and 100% BUSCO completeness. The differences observed between the assemblies highlight the importance of read legth amd sequencing accuracy in determining assembly quality. 

## 9. Assembly graphs

![Flye assembly graph](./results/figures/flye.jpg)

*Figure 4. Polished genome assembly graph visualized using Bandage.*

![SPAdes assembly graph](./results/figures/spades.jpg)

*Figure 5. Genome assembly graph generated by SPAdes and visualized using Bandage.*