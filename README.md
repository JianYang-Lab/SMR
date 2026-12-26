# SMR

The SMR software tool was originally developed to implement the SMR & HEIDI methods to test for pleiotropic association between the expression level of a gene and a complex trait of interest using summary-level data from GWAS and expression quantitative trait loci (eQTL) studies ([Zhu et al. 2016 Nature Genetics](https://www.nature.com/articles/ng.3538/)). The SMR & HEIDI methodology can be interpreted as an analysis to test if the effect size of a SNP on the phenotype is mediated by gene expression. This tool can therefore be used to prioritize genes underlying GWAS hits for follow-up functional studies. The methods are applicable to all kinds of molecular QTL (xQTL) data, including DNA methylation QTL (mQTL) and protein abundance QTL (pQTL).

Software website: https://yanglab.westlake.edu.cn/software/smr/

## Documentation

- [Build SMR](docs/build.md): dependencies, building, testing, packaging and installing `smr`.
- [CLI guide](docs/user/cli_guide.md): invocation, actions, option groups, input formats and examples.
- [Development guide](docs/development/dev.md): source layout, command dispatch, tests and the reference binary.
- [SMR MCP server](.claude/mcp/CLAUDE_CODE_USAGE.md): client configuration and tools for AI assistants.
