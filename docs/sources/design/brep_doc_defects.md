# Défauts de code relevés pendant la documentation BREP

| | |
|---|---|
| Objet | Défauts du noyau BREP, des échanges et des bindings trouvés en rédigeant la documentation, à corriger dans une PR de code, hors de la branche de documentation |
| Statut | Transmise le 2026-11-24 à la session « Implémenteur » ; corrigée sur `fix/brep-doc-defects`, commit 8e7c7c6 (partie de master 3a55b49), puis 13a1c0b (revue) et 9766cdb (`BRepError.shapes` en tuple) ; en revue : PR #248, non fusionnée : voir « Corrections » |
| Source | `docs/sources/brep/limits.md`, « Defects found while writing this guide » ; constatés en exécutant les exemples de `docs/sources/brep/examples/` le 2026-11-23 |
| Base | bindings de master 3a55b49 (après les PR 241 à 245) pour la corde constante ; base c88445f pour les autres |

La documentation ne montre pas une fonction tant qu'elle est fausse ; elle nomme le défaut dans
ses limites. Une fois un défaut corrigé, retirer sa ligne de `limits.md` et adapter la page citée.

| Défaut | Source | Ce que dit la doc | Ce qu'il faudrait |
|---|---|---|---|
| Après un échec, `BRepError.shapes` peut nommer des entités de la tentative que le retour arrière a effacées (`m.alive` faux pour elles) au lieu des entités données. Congé de la plaque percée : `[m2.alive(x) for x in error.shapes]` rend `[False, False]` | `gbs-brep/fillet.h` (et toute opération transactionnelle qui remplit `shapes`) ; exemple `concepts.py`, `errors` | `concepts/invariants_and_errors.md` | `shapes` désigne des entités vivantes après le retour arrière : les entités données, ou celles du modèle restauré |
| IGES : sur une face naturelle d'une surface de révolution (couture, cercle, couture inversée, cercle), libIGES perd le dernier segment de chaque bord, et `IgesExportReport` ne le dit pas | `gbs-io/iges_brep.h` | `guide/11_data_exchange.md` | contourner ou signaler (avertissement dans le rapport), et tester la relecture du bord complet |
| `IgesWriter.add_brep` sur une forme morte rend un rapport de 0 face au lieu de lever | `python/gbsbind.cpp:741-743`, `gbs::add_brep` | `guide/11_data_exchange.md` | lever `invalid_id` (ou l'équivalent du noyau) |
| L'écrivain STEP saute en silence un co-edge sans pcurve, quand sa note de conception annonce une erreur | `gbs-io/step/writer.h` ; `docs/sources/design/step_writer.md` § 7 | `guide/11_data_exchange.md` | aligner le code sur la note (erreur), ou la note sur le code |
| `read_step` avec `target_unit_mm` dans un modèle non vide d'une autre unité lève `invalid_file`, code trompeur : le fichier est bon | `gbs-io/step/reader.h` | `guide/11_data_exchange.md` | un code qui dise le conflit d'unités (`invalid_argument` ou dédié) |
| Un congé refusé pour son `angular_tol` dit que la surface ne peut être approchée à `approx_tol` | `gbs-brep/fillet.h` | `guide/08_fillets_and_chamfers.md`, Options | message qui nomme la tolérance réellement violée |
| Un congé de corde constante entre deux plans est une B-spline rationnelle (`exact` faux, `variable` vrai, sur le cylindre à 4e-13), quand sa note (§ 4.3) et la galerie annoncent un cylindre de rayon c/(2 sin(φ/2)). Pentagone extrudé, corde 0,3 ; boîte, corde → rayon c/√2 | `gbs-brep/fillet.h` (`fillet_chordal`, `fillet_chordal_geometry`) ; `docs/sources/design/brep7_pr02_conic_chordal.md` § 4.3 ; exemple `conics.py` | `guide/08_fillets_and_chamfers.md` (Limits), `architecture/fillets.md` | rendre le `CylindricalSurface` exact quand les faces sont planes (angle constant), comme le congé à rayon constant |
| La flèche par défaut, 1e-3 de la diagonale, est prise sur la boîte englobante échantillonnée : 2,5 % plus petite qu'annoncé sur une sphère | `gbs-brep/mesh.h` | `guide/10_meshing.md` | prendre la boîte exacte, ou dire « boîte échantillonnée » dans la doc du paramètre |
| Une face arrêtée à `max_points` est listée à la fois dans `incomplete` et dans `folded` | `gbs-brep/mesh.h` | `guide/10_meshing.md` | ne la mettre que dans `incomplete` (elle n'est pas repliée) |
| Python : `shell.faces[0] = ...` modifie une copie et ne fait rien ; le `repr` d'un `CheckEntry` ne dit pas le type de son entité ; `IgesExportReport` n'a pas de `repr` ; `IgesWriter.model()` n'est pas lié (les fichiers IGES sont toujours en millimètres) | `python/gbsBindBrep.cpp`, `python/gbsbind.cpp` | `guide/`, référence Python | liste en lecture seule (ou propriété qui lève à l'affectation), `repr` complets, lier `model()` |

## Corrections

Commit 8e7c7c6 de `fix/brep-doc-defects` (911 tests C++, 166 tests Python selon l'Implémenteur).
Les exemples de la doc ont été lancés le 2026-11-24 sur ses bindings : la colonne de droite dit ce
qui casse. La doc décrit encore le comportement d'avant tant que la correction n'est pas fusionnée.

| # | Défaut | Correction | Effet sur la doc |
|---|---|---|---|
| 1 | `BRepError.shapes` après retour arrière | les entités du modèle d'avant l'opération que l'échec concerne, vivantes (une arête donnée, ou sa voisine où la bande est trop large) ; congés, chanfreins, booléens, épaississement | `concepts.py` (`errors`, `[False, False]`) et `concepts/invariants_and_errors.md` |
| 2 | IGES, bords des faces de révolution | un fil qui repasse par son premier sommet commence au milieu d'un co-edge ; `IgesExportReport.lost_segments` compte ce qui est encore refusé ; révolution, sphère, cylindre relus complets | `exchange.py` (rapport IGES), `guide/11_data_exchange.md` |
| 3 | `add_brep` sur une forme morte | lève `invalid_id` | `guide/11_data_exchange.md` |
| 4 | STEP, co-edge sans pcurve | `MissingPCurve` quand les pcurves sont écrites ; `step_writer.md` § 7 précisé | `guide/11_data_exchange.md` |
| 5 | `read_step`, conflit d'unités | `invalid_options` au lieu de `invalid_file` | `exchange.py:290` échoue |
| 6 | congé refusé pour `angular_tol` | le message nomme la tolérance violée | `guide/08_fillets_and_chamfers.md`, Options |
| 7 | corde constante entre plans | `CylindricalSurface` exacte de rayon c/(2 sin(φ/2)), `exact` vrai, `variable` faux ; contacts au paramétrage du congé à rayon constant | `conics.py:181` échoue ; `guide/08`, `architecture/fillets.md`, `limits.md` |
| 8 | flèche par défaut | 1e-3 de la diagonale de la boîte exacte, `exact_bounding_box` (5152f9b, demandé par Sébastien) ; `bounding_box` inchangée | `meshing.py` (`verify`) et `guide/10_meshing.md` : note « Fixed after this version » |
| 9 | `max_points` : `incomplete` et `folded` | seulement `incomplete` | `meshing.py:318` échoue |
| 10 | listes Python, `repr`, `IgesWriter.model()` | `Shell.faces`, `Wire.coedges`, `Face.wires`, `Solid.voids`, `Compound.shapes` rendent des tuples (remplacés en assignant une séquence) ; `repr` de `CheckEntry` et `IgesExportReport` ; `IgesWriter.model()` lié (`IgesModel`, `IgesUnit`) | rupture d'API : `concepts.py:526` (`voids == []`), `building.py:507` (`wires == [...]`), `exploring.py:133` (`uses[0] = ...`) échouent ; les références Python BREP et géométrie (`IgesModel`, `IgesUnit`) à régénérer |
