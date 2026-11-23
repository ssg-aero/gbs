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
| `moved_to_constraints` (courbe) passe `constraints` au lieu de `constraints_delta` | `gbs/bscshaping.h:155` | lecture | — |
| `BSCurve2d_f` précédé d'une ligne `template` orpheline | `gbs/bscurve.h:827` | lecture | — |
| `gbs.tangential_direction` lié à `gbs::normal_direction` | `python/gbsbind.cpp:659-664` | lecture | — |
| `increaseDegree` vers un degré ≥ 13 rend une courbe fausse sans erreur : `increase_bezier_degree` appelle `binomial_law<T, int>`, dont le `factorial` en `int` déborde au-delà de 12!. La cubique de `curves.py` élevée au degré 12 est exacte à 2e-15 ; au degré 13 l'écart est 13,7, au degré 14 il est 397 | `gbs/knotsfunctions.ixx:839`, `gbs/math.ixx:44-67` | exécution Python, 2026-11-23 | `algorithms/evaluation_and_knots.md`, limites |
