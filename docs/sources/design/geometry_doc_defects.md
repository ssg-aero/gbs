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
| `gbs.loft` sur des courbes qui ne sont pas des `BSCurve` (conversion par `to_bs_curve`, échantillonnage par déviation) : la B-spline de remplacement peut s'arrêter avant la borne haute de la courbe. Deux arcs de `build_circle_arc(r, 0, π)` loftés avec `dev = 0.01` (défaut) donnent une surface sur u ∈ [0 ; 3,141460708] au lieu de π ; avec `dev = 1e-5`, 3,1415926535 | `gbs/loft/loftCurves.h:119` ; échantillonnage `deviation_based_params`, `gbs/bscanalysis.h:598` | exécution Python, 2026-11-23 (`lofting.py`, `other_sections`) | `guide/07_building_surfaces.md` : avertissement |
| `interpolate_c1(points)` sans dérivées : tangentes nulles aux deux extrémités (vitesse nulle, tangente unitaire indéfinie) | `gbs/bscinterp.h:707-709` | exécution Python, 2026-11-23 (`interpolation.py`, `verify`) | `guide/05_interpolation.md` : avertissement |
