# Défauts de code relevés pendant la documentation de la géométrie

| | |
|---|---|
| Objet | Défauts du code de géométrie trouvés en rédigeant la documentation, à corriger dans une PR de code, hors de la branche de documentation |
| Statut | Corrigée par la PR #247 (`fix/geometry-defects`), fusionnée dans master le 2026-11-24 (ba3892c). La branche de doc `docs/guide` n'a pas reçu master : la doc dit les deux comportements, voir « Corrections » |
| Source | `geometry_doc_inventory.md` § 2.2 ; chaque ligne dit si le défaut est confirmé par une exécution |

La documentation ne montre pas une fonction tant qu'elle est fausse ; elle la nomme dans ses
limites.

| Défaut | Source | Confirmé par | Ce que dit la doc |
|---|---|---|---|
| `BSSurfaceGeneral::pole(i, j)` lit l'indice `j + i * nPolesU` : le premier argument est le rang selon v, à l'inverse de son commentaire et du rangement `i + nPolesU * j`. Sur une surface 3 × 2, `pole(2, 0)` lève `IndexError` et `pole(0, 1)` rend le pôle 1 | `gbs/bssurf.h:680` | exécution Python, 2026-11-23 (`concepts.py`, `surface_poles`) | `concepts/parametrization.md` : lire les pôles dans `poles()` |
| `CurveOnSurface::value(u, 2)` : `d2u_ * D1U + d2u_ * D1V`, le second facteur devrait être `d2v_` | `gbs/curveonsurface.h:57` | exécution Python, 2026-11-23 : `value(0.5, 2)` rend (-1,186 ; -1,186 ; -13,82) quand la différence finie de la dérivée première donne (-1,186 ; 1,122 ; -13,61) (courbe et surface de `curves.py`, `curve_on_surface`) | `guide/02_curves.md` : avertissement, n'utiliser que le point et la dérivée première |
| `moved_to_constraints` (courbe) passe `constraints` au lieu de `constraints_delta` : la courbe est déplacée de la valeur donnée, pas vers elle. Demander le point (3 ; 2,5) en u = 0,5 rend une courbe qui passe en (6,5 ; 3,97) | `gbs/bscshaping.h:155` | exécution Python, 2026-11-23 | `guide/08_editing_and_joining.md` : avertissement |
| `gbs.extended(surface, …)` est lié à `gbs::extention` : rend la bande ajoutée seule (bornes [1 ; 1,155] en u), pas la surface prolongée | `python/gbsBindSurfaceTools.h:81-89` | exécution Python, 2026-11-23 | `guide/08_editing_and_joining.md` : avertissement |
| `gbs.join(c1, c2)` ne vérifie pas que les courbes se touchent : le pôle commun est la moyenne des deux extrémités, sans erreur | `gbs/bsctools.h` (`join`) | exécution Python, 2026-11-23 (`joining.py`, `verify`) | `guide/08_editing_and_joining.md` : avertissement |
| `BSCurve2d_f` précédé d'une ligne `template` orpheline | `gbs/bscurve.h:827` | lecture | — |
| `gbs.tangential_direction` lié à `gbs::normal_direction` | `python/gbsbind.cpp:659-664` | lecture | — |
| `increaseDegree` vers un degré ≥ 13 rend une courbe fausse sans erreur : `increase_bezier_degree` appelle `binomial_law<T, int>`, dont le `factorial` en `int` déborde au-delà de 12!. La cubique de `curves.py` élevée au degré 12 est exacte à 2e-15 ; au degré 13 l'écart est 13,7, au degré 14 il est 397 | `gbs/knotsfunctions.ixx:839`, `gbs/math.ixx:44-67` | exécution Python, 2026-11-23 | `algorithms/evaluation_and_knots.md`, limites |
| **Loft faux quand les paramètres des sections sont grands.** Deux `BSCurve3d` aux nœuds strictement identiques (écart 0), de bornes [0 ; 3141,46], loftées par `gbs.loftbs` : la surface reçoit un nœud en double (multiplicité 2 en 1613,96, 20 pôles au lieu de 18) et s'écarte de 521 de la première section (rayon 1000). Les mêmes sections ramenées à [0, 1] par `changeBounds` donnent 18 pôles et un écart de 1,2e-4. Cause probable : comparaison de nœuds à `knot_eps` absolu (2,2e-14) dans `unify_knots`, incohérente à cette échelle. Touche `gbs.loft` sur toute section convertie (`to_bs_curve` paramètre par la longueur des échantillons) d'une pièce de grande taille | `gbs/loft/loftBase.h:115-116`, `gbs/bsctools.h` (`unify_knots`), `gbs/gbsconstants.h:28` | exécution Python, 2026-11-23 : arcs de rayon 1000, voir le relevé de la documentation | `guide/07_building_surfaces.md` : avertissement et contournement |
| Conversion des sections d'un loft (`to_bs_curve`) : la tolérance de l'ajustement est fixe (`approx_dev_max` 1e-3, `approx_dev_avg` 1e-4, absolues) quel que soit `dev`, qui ne règle que l'échantillonnage (critère d'angle) ; la section convertie perd son paramétrage (longueur de corde des échantillons, non normalisée). Le commentaire de `to_bs_curve` dit « maximum deviation for the curve approximation » | `gbs/bsctools.h:197-213`, `gbs/bscapprox.h:363-367` | lecture et exécution Python, 2026-11-23 | `guide/07_building_surfaces.md` |
| `gbs.length` sur une courbe aux bornes infinies (`Line2d`) rend 10100,0 (règle de Gauss) ou `inf` (adaptatif) au lieu de lever | `gbs/bscanalysis.h` (`length`) | exécution Python, 2026-11-23 | `guide/09_analysis.md` |
| `gbs.max_coordinate(crv, 1, 0.0)` (et `gbs.min_coordinate`, même code) rend (1,0 ; 0,25) sur une courbe dont l'ordonnée maximale est 2,10 | `gbs/extrema.h:247-282` | exécution Python, 2026-11-23 | `guide/09_analysis.md`, limites |
| `interpolate_c1(points)` sans dérivées : tangentes nulles aux deux extrémités (vitesse nulle, tangente unitaire indéfinie) | `gbs/bscinterp.h:707-709` | exécution Python, 2026-11-23 (`interpolation.py`, `verify`) | `guide/05_interpolation.md` : avertissement |
| `bench/CMakeLists.txt` : `bench_arc_length_derivatives`, `bench_eval_compare`, `bench_interp`, `bench_loft` et `bench_approx` ne lient pas `TBB::tbb` : sous Linux (libstdc++) leur édition de liens échoue, les en-têtes appelant les politiques parallèles. Corrigé le 2026-11-24 (les cinq cibles lient `TBB::tbb`) | `bench/CMakeLists.txt:18-38` | construction sur Ubuntu 20.04, clang 22.1.7, 2026-11-24 | — |
| `gbs.rotate(pt, angle, center)` et `gbs.scale(pt, s, center)` (formes en place sur un point) ne font rien en Python : la liste Python est convertie en `std::array` par copie, la copie est modifiée et jetée. Les formes `rotated` et `scaled` rendent le point attendu | `python/gbsbind.cpp:581-584`, `611-616` | exécution Python, 2026-11-23 (`transformations.py`) | `guide/12_transformations.md` : avertissement |
| `gbs.project_points(srf, pts, …)` ne fait rien en Python pour la même raison : la liste de points est copiée, la fonction C++ modifie la copie et ne rend rien | `python/gbsbindmesh.cpp` (`project_points`) | exécution Python, 2026-11-23 (`grids.py`) | `guide/13_meshing.md` : avertissement |

## Corrections

Commits d946b39 et b03e687 de `fix/geometry-defects` (918 tests C++, 170 tests Python selon
l'Implémenteur). Les exemples de la doc ont été lancés le 2026-11-24 sur ses bindings. La doc décrit
encore le comportement d'avant tant que la correction n'est pas fusionnée.

| Défaut | Correction | Effet sur la doc |
|---|---|---|
| `pole(i, j)`, `CurveOnSurface::value(u, 2)`, `moved_to_constraints`, `extended`, `BSCurve2d_f`, `tangential_direction`, `increaseDegree` ≥ 13, loft à grands paramètres, `length` non borné, `max/min_coordinate`, `rotate`/`scale` d'un point, `project_points` | corrigés (d946b39), avec `approx(crv, u1, u2, …)` qui échantillonne entre u1 et u2 | fait le 2026-11-24 : les avertissements des pages citées sont des notes « Fixed after this version » qui disent les deux comportements ; les lignes de `limits.md` commencent par « Fixed after this version: » ; les scripts d'exemple vérifient l'un ou l'autre selon le module chargé (constante `FIXED`). `tangential_direction` rendait déjà la tangente en Python sur la base (mesuré) : rien à changer dans la doc. Notes à retirer après fusion |
| `interpolate_c1(points)` sans dérivées | tangentes d'extrémité estimées (Bessel) au lieu de nulles (d946b39) | fait : `interpolation.py` vérifie les deux comportements ; note dans `guide/05_interpolation.md` |
| `gbs.join` sans contrôle de contact | tolérance optionnelle : `join(c1, c2, tol=…)` lève `ValueError` au-delà ; sans `tol`, moyenne des extrémités comme avant (b03e687, décision de Sébastien) | fait : `guide/08_editing_and_joining.md` garde la description de la moyenne et ajoute une note sur `tol` ; `joining.py` vérifie `tol` quand il existe (constante `JOIN_TOLERANCE`) |
| `to_bs_curve`, tolérance d'ajustement fixe | commentaire corrigé seulement : comportement gardé (décision de Sébastien) | la doc reste juste |
| lien TBB des bancs | 4a13665, sur la branche de doc (`docs/guide`) | — |
| `build_3pt_tg_vec` : tangentes des deux extrémités prises sur les cordes, non divisées par les paramètres (et le double de la dernière corde à la fin) ; justes pour des paramètres espacés de 1 seulement. Relevé à la revue de la PR, pas pendant la rédaction | d7c4443 (revue de la PR #247) : différences divisées, comme à l'intérieur ; `std::invalid_argument` pour moins de deux points | fait le 2026-11-24 : note dans `guide/05_interpolation.md`, ligne de `limits.md`, `interpolation.py` vérifie les deux formules (constante `REVIEWED`). Sur les points du chapitre, première tangente (1,24 ; 2,78) avant, (0,34 ; 1,44) après ; aucune figure ne change |
| `approx(crv, u1, u2, …)` ignorait `u1` et `u2` | d946b39 | fait le 2026-11-24 (oublié à la première passe) : `guide/06_approximation.md`, ligne de `limits.md`, `approximation.py` vérifie les bornes rendues |
| Revue de la PR #247, côté Python : `pole` rend une copie et `set_pole` remplace un pôle ; `pole(i, j)` vérifie chaque indice dans sa plage ; `max_coordinate` et `min_coordinate` ont un `Xi` optionnel ; `move_to_constraints_delta` rend les pôles | d7c4443 | fait le 2026-11-24 : `guide/02_curves.md`, `concepts/parametrization.md`, `guide/09_analysis.md`, `limits.md` ; `curves.py`, `concepts.py` et `analysis.py` les vérifient quand le module les a |

Vérification du 2026-11-24 sur les bindings de master ba3892c (construits pour l'occasion) : les 18
tests de la doc de géométrie passent, et les 59 figures sont identiques à celles de la base. À faire
à la fusion de master dans la branche de doc : retirer les notes « Fixed after this version » et les
lignes de défauts de `limits.md`, décrire directement le nouveau comportement, retirer les constantes
`FIXED`, `REVIEWED` et `JOIN_TOLERANCE` des scripts, régénérer `reference/python.md`.
