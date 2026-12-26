---
name: smr-codebase
description: >
  Teaches AI coding agents how to work effectively with the SMR
  (Summary-data-based Mendelian Randomization) C++ codebase. Covers
  architecture, data formats, build system, statistical methods, and
  common pitfalls.
triggers:
  - SMR
  - smr codebase
  - mendelian randomization
  - eQTL
  - BESD
  - HEIDI
  - GWAS summary
---

# SMR Codebase Skill

**SMR** (Summary-data-based Mendelian Randomization) is a C++17 command-line tool testing pleiotropic associations between molecular traits (gene expression, DNA methylation, protein abundance) and complex traits from GWAS and xQTL summary data, via the SMR test and the HEIDI (Heterogeneity in Dependent Instruments) test (Zhu et al. 2016, Nature Genetics).

## Where to read

- [AGENTS.md](../../../AGENTS.md): compatibility contract, style, target architecture and verification gates.
- [Build SMR](../../../docs/build.md): dependencies, configure and build, tests, coverage, install and packaging.
- [CLI guide](../../../docs/user/cli_guide.md): invocation, run contract, actions, option groups and text input formats.
- [Development guide](../../../docs/development/dev.md): source layout, command dispatch, data conventions and regression rules.
- [Blocked LD computation](../../../docs/development/blocked_ld.md): `.bld` binary layout and blocked algorithm.
- [SMR MCP server](../../mcp/CLAUDE_CODE_USAGE.md): client configuration and the 17 MCP tools.
- `ChangeLog` for release history and <https://yanglab.westlake.edu.cn/software/smr/> for methods and website documentation.

## Project facts

- **Version**: `#define SMR_VERSION` in `src/config.h` (CMake reads it from there; do not hardcode versions elsewhere).
- **License**: the root `LICENSE` is GPL v2. Do not rewrite or harmonize source-file copyright or license headers without explicit maintainer approval.
- **Documentation rule**: documentation and comments must match the current source; when a document and the code disagree, check the code and report the conflict rather than guessing.
