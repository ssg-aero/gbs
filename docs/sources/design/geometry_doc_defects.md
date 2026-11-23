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
| `CurveOnSurface::value(u, 2)` : `d2u_ * D1U + d2u_ * D1V`, le second facteur devrait être `d2v_` | `gbs/curveonsurface.h:57` | lecture | — |
| `moved_to_constraints` (courbe) passe `constraints` au lieu de `constraints_delta` | `gbs/bscshaping.h:155` | lecture | — |
| `BSCurve2d_f` précédé d'une ligne `template` orpheline | `gbs/bscurve.h:827` | lecture | — |
| `gbs.tangential_direction` lié à `gbs::normal_direction` | `python/gbsbind.cpp:659-664` | lecture | — |
