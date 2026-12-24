S1 Data. Fitted parameters and f2 for every gene in every group.
One row per gene and group (129,507 rows: 79,356 Tabula Sapiens, 39,243 Tabula Muris Senis in 36 age-pooled and
30 single-mouse groups, 10,908 Tabula Microcebus). Four age-pooled Tabula Muris Senis groups contain a single mouse
and are identical to single-mouse groups (G1 = G37, G28 = G58, G31 = G59, G35 = G64); both copies are listed.
Columns
  atlas, table      atlas and the supporting table that lists the group (S1, S3 or S5 Table)
  group_id, group   group ID as in that table (G1, ...) and the internal group name
  tissue, cell_type, individual, age, age_unit   as in the table ('pooled: ...' lists the mice of an age-pooled group)
  gene              gene symbol (mouse lemur: annotated symbol or LOC identifier)
  mean_umi, fano_umi   mean and Fano factor of the raw UMI counts of the gene over the cells of the group
  k_on, k_off, k_eff   maximum-likelihood rates in units of the mRNA degradation rate (Eq 17; k_eff = p*rho*T_M)
  alpha, beta       scaled active and inactive durations, 1/k_off and 1/k_on
  p, gamma          assumed capture efficiency and gamma = k_eff/p
  f2                switching-noise fraction, Eq 12 (computed as Eq 21)
  fit_at_bound      parameters that ended within 0.01 (log scale) of the bounds log k_on, log k_off in [-7, 7],
                    log k_eff in [-7, 10]; empty if none
