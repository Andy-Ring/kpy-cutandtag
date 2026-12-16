# Study inputs and credit

The 93 distinct study files in data/ are compressed individually with XZ or collected in summary_tables.zip. The index keys are SHA-256 digests. Filenames alone are not unique. The study manifest expands these files and three newly constructed inputs into 152 paths. Repeated digests share a source. The original GEO counts are deduplicated and filtered for gene symbols. Two biochemical tables are calculated from publisher workbooks. The reference tables serve as comparison targets or figure inputs. External checksums are in geo.sha256 and pipe/inputs_manifest.tsv.

## Sources

- Ring and Xi, derived tables, simulations and quality control. Please cite this release and the original datasets.
- Song et al. (2026), [Lysine pyruvylation couples glycolytic flux to epigenetic regulation](https://doi.org/10.1038/s42255-026-01556-2). The downloads include GSE315216, GSE315215, GSE295252 and publisher files MOESM14 and MOESM17. Alignment summaries and reconstructed counts use BioProject PRJNA1395137.
- Gene Expression Omnibus. Comparator estimates use GSE97384, GSE271951, GSE249158, GSE292106, GSE252140 and GSE153034. Enzyme screens use GSE250424, GSE105951, GSE158833 and GSE309350. See the [GEO terms](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html).
- Promoter features summarize NCBI GRCh38.p14, UCSC hg38, GENCODE v44, ENCODE ENCSR000EJR, GSM5825631, GSE270033 and GSE235010. Annotations and accessibility measurements were mapped to genes or promoter intervals and summarized.
- MSigDB Human v2024.1.Hs, Hallmark, GO Biological Process and Reactome. Copyright Broad Institute, Massachusetts Institute of Technology and Regents of the University of California. [MSigDB terms](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp) and [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The study uses derived indicator columns and pathway statistics after gene matching and filtering. The collection files are retrieved directly. Please cite Subramanian et al. (2005), Liberzon et al. (2015), the Gene Ontology Consortium and Reactome.

The MIT license applies to original software. Third-party data retain their own terms. The publisher workbooks, full gene set files and primary sequencing reads are excluded.
