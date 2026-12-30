# Discovery-model uncertainty evaluation

Members per ensemble: 3. Nominal coverage 90 %.

### Pooled over targets, equal weight per target

| variant | coverage | worst fold | width | in-domain | out-of-domain | adopt |
|---|---|---|---|---|---|---|
| seedA | 0.909 | 0.890 | 2.85 | 0.916 | 0.676 | baseline |
| seedB | 0.895 | 0.870 | 3.73 | 0.897 | 0.854 | False |
| seedC | 0.908 | 0.890 | 2.81 | 0.909 | 0.760 | True |
| bootA | 0.913 | 0.894 | 2.92 | 0.919 | 0.688 | False |
| bootB | 0.890 | 0.866 | 3.73 | 0.893 | 0.801 | False |
| bootC | 0.911 | 0.894 | 2.89 | 0.913 | 0.758 | False |
