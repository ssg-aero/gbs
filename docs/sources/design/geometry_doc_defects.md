# Défauts de code relevés pendant la documentation de la géométrie

| | |
|---|---|
| Objet | Défauts du code de géométrie trouvés en rédigeant la documentation, à corriger dans une PR de code, hors de la branche de documentation |
| Statut | Liste ouverte, tenue à jour au fil des chapitres |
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
| **Loft faux quand les paramètres des sections sont grands.** Deux `BSCurve3d` aux nœuds strictement identiques (écart 0), de bornes [0 ; 3141,46], loftées par `gbs.loftbs` : la surface reçoit un nœud en double (multiplicité 2 en 1613,96, 20 pôles au lieu de 18) et s'écarte de 521 de la première section (rayon 1000). Les mêmes sections ramenées à [0, 1] par `changeBounds` donnent 18 pôles et un écart de 1,2e-4. Cause probable : comparaison de nœuds à `knot_eps` absolu (2,2e-14) dans `unify_knots`, incohérente à cette échelle. Touche `gbs.loft` sur toute section convertie (`to_bs_curve` paramètre par la longueur des échantillons) d'une pièce de grande taille | `gbs/loft/loftBase.h:115-116`, `gbs/bsctools.h` (`unify_knots`), `gbs/gbsconstants.h:28` | exécution Python, 2026-11-23 : arcs de rayon 1000, voir la session de documentation | `guide/07_building_surfaces.md` : avertissement et contournement |
| Conversion des sections d'un loft (`to_bs_curve`) : la tolérance de l'ajustement est fixe (`approx_dev_max` 1e-3, `approx_dev_avg` 1e-4, absolues) quel que soit `dev`, qui ne règle que l'échantillonnage (critère d'angle) ; la section convertie perd son paramétrage (longueur de corde des échantillons, non normalisée). Le commentaire de `to_bs_curve` dit « maximum deviation for the curve approximation » | `gbs/bsctools.h:197-213`, `gbs/bscapprox.h:363-367` | lecture et exécution Python, 2026-11-23 | `guide/07_building_surfaces.md` |
| `gbs.length` sur une courbe aux bornes infinies (`Line2d`) rend 10100,0 (règle de Gauss) ou `inf` (adaptatif) au lieu de lever | `gbs/bscanalysis.h` (`length`) | exécution Python, 2026-11-23 | `guide/09_analysis.md` |
| `gbs.max_coordinate(crv, 1, 0.0)` rend (1,0 ; 0,25) sur une courbe dont l'ordonnée maximale est 2,10 | `gbs/extrema.h:247-282` | exécution Python, 2026-11-23 | `guide/09_analysis.md`, limites |
| `interpolate_c1(points)` sans dérivées : tangentes nulles aux deux extrémités (vitesse nulle, tangente unitaire indéfinie) | `gbs/bscinterp.h:707-709` | exécution Python, 2026-11-23 (`interpolation.py`, `verify`) | `guide/05_interpolation.md` : avertissement |
