# mutations.vcf

`get-mutations` writes `mutations.vcf` under `<save-path>/<class>/` in sites-only VCF 4.3 format. The header includes `##fileformat=VCFv4.3`, `##source=GRAMEP <version>`, and one `##contig` line with length per reference contig.

| Column | Meaning |
|---|---|
| `#CHROM` | Reference contig name |
| `POS` | 1-based start position of the variant |
| `ID` | Always `.` |
| `REF` | Reference allele (includes preceding base for indels) |
| `ALT` | Alternative allele (includes preceding base for indels) |
| `QUAL` | Always `.` |
| `FILTER` | Always `.` |
| `INFO` | Semicolon-separated variant annotations listed below |

`INFO` fields:

| Key | Meaning |
|---|---|
| `AC` | Number of samples carrying the event |
| `AN` | Total number of samples in the class |
| `AF` | Fraction of samples carrying the event (`AC / AN`) |
| `NK` | Distinct exclusive k-mers that cover the event |
| `TYPE` | Event type: `SNP`, `INS`, or `DEL` |

## Example

```text
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
syn_ref	3050	.	A	C	.	.	AC=20;AN=20;AF=1.000000;NK=15;TYPE=SNP
syn_ref	3100	.	C	G	.	.	AC=18;AN=20;AF=0.900000;NK=15;TYPE=SNP
```
