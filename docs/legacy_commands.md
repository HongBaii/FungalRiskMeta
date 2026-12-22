# Historical commands and release compatibility

[Project overview](../README.md) · [Workflow guide](workflow.md)

Earlier development versions of FungalRiskMeta described separate commands for species profiling, resistance evidence and integrated reporting. Some of those commands and their supporting files are absent from the public v1.0 package.

The historical command sequence is not a prerequisite for interpreting v1.0 results. Older reports may use different reference sets, units of evidence or scoring rules. A shared column name alone does not establish that two values are comparable.

For comparisons with archived reports, record the software version, reference release and score definitions used in each study. If these details are missing, identify the affected results as having uncertain comparability.

The public release version is recorded in [package metadata](../pyproject.toml). The [results overview](../README.md#results) describes the current output files.
