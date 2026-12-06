# Archive SCCI / torsion — v0.2.1 (6 déc. 2026)
Vérifié par exécution : code/grid_torsion_monitor.py (+demo_log.txt), code/qldpc_audit.py (+qldpc_audit_log.txt),
code/plot_mu_sweep.py + mu_sweep_pvalues.csv -> pvalues_vs_mu.png, paper_torsion_nilsson.pdf,
c/grid_torsion_kernel.c (compilé gcc -Wall -Wextra -std=c99 sans avertissement ; 12 cas comparés au module Python,
écart max 3.97e-12 ; ASan/UBSan sans erreur ; journal c/test_kernel_log.txt ; test : python3 c/test_kernel_vs_python.py).
NON archivé (scripts indisponibles) : test_magic_betti.py, nilsson_lund.py. Les valeurs du tableau 1 et du balayage en mu
sont PROVISOIRES (journaux de session), à régénérer avant soumission.
Noyau C : NMAX = 64 (V,E,T <= 64, matrices reelles <= 128x128), sans allocation dynamique. Contrats ACSL (bornes, assigns,
variants de boucles) présents mais NON vérifiés par Frama-C (non installé dans l'environnement de rédaction). Commande à lancer :
  frama-c -wp -wp-rte -wp-prover alt-ergo -wp-timeout 30 c/grid_torsion_kernel.c
Attendu : des obligations de finitude flottante (sqrt, log, divisions) resteront ouvertes ; aucune preuve n'est revendiquée.
Écarté volontairement : le grid_torsion_wp.c collé précédemment (source corrompue, non compilable) et build_and_verify.sh.

Journal Frama-C 33.0 (Arsenic) : le premier lancement (v0.2) a échoué à l'analyse des annotations : "unbound logic variable DMAX"
(les macros C ne sont pas développées dans l'ACSL sans -pp-annot). v0.2.1 remplace les macros par des littéraux (64, 128, 60) dans
les blocs ACSL ; le code C est inchangé (12 cas toujours identiques à la référence Python). WP n'a pas encore été exécuté sur v0.2.1.
