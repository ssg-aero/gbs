# Plan de la documentation de la partie géométrique de gbs

| | |
|---|---|
| Objet | Plan de la documentation publique de gbs hors noyau BREP : documentation technique et guide d'utilisation illustré |
| Base | `geometry_doc_inventory.md` (même dossier), établi sur `origin/master` au commit 3eaf9ae |
| Branche | `docs/geometry-guide`, empilée sur `docs/brep-guide`, non poussée ; réunie le 2026-11-24 avec le BREP dans `docs/guide`, la branche unique de la documentation |
| Statut | Validé le 2026-11-23 : recommandations du § 7 retenues. Question 1 : branche recréée depuis la tête de `docs/brep-guide` (e1d1bdc). Question 5 : les bancs parallèles seront rejoués sur les deux machines Linux à 64 fils de Sébastien (192.168.0.109, EPYC 7773X ; 192.168.0.23, EPYC 7702) |
| État | Rédigé le 2026-11-23 : étapes 0 à 13 faites, un commit par étape ; Sphinx `-W` sans avertissement ; 18 tests Python et 12 cas C++ passent. Bancs parallèles rejoués le 2026-11-24 sur `.109` (EPYC 7773X, 64 cœurs), dans un environnement micromamba `gbs-bench` créé pour cela (copie de `gbs-occt8` de `.23`, sysroot 2.28 pour la glibc 2.31 d'Ubuntu 20.04) ; sorties dans `docs/sources/geometry/bench/linux`. Non rejoués : la comparaison avec SciPy et le lissage elliptique, attribués à juin 2026 ; les défauts de code trouvés sont dans `geometry_doc_defects.md`, non corrigés ici. Branche non poussée, sans PR |
| Pendant | `brep_doc_plan.md` (branche `docs/brep-guide`), validé et rédigé le 2026-11-23 : ses choix sont repris ici |

## 1. Périmètre

Documenté : `gbs/` (fonctions de base, nœuds, courbes, surfaces, géométrie élémentaire exacte,
construction, interpolation, approximation, outils, mise en forme, analyse, extrema,
minimisation, intersections, transformations, exécution parallèle), `gbs-mesh/` et
`inc/topology/`, `gbs-io/` hors STEP et IGES de topologie, `gbs-render/` et les aides de tracé
Python, `gbs-occt/`, `gbs-cuda/` (un paragraphe sur son état), et les bindings Python
correspondants.

Non documenté ici : `gbs-brep/`, le maillage de formes, STEP, IGES de topologie, l'OBJ et le STL
des maillages de formes. La page de l'usage de `fill_n_sided` existe déjà dans le guide BREP
(chapitre 9) : la doc de géométrie y renvoie. Les zones frontières sont au § 3 de l'inventaire.

## 2. Choix repris de la documentation BREP

Validés par Sébastien le 2026-11-23 pour le BREP, repris sans changement :

- **Format** : MyST Markdown (`myst-parser`), directives Sphinx par `{eval-rst}`,
  `{doxygenfile}`, `{literalinclude}`.
- **Langue** : anglais pour la doc publiée ; les notes françaises de `docs/sources/design/`
  restent les sources, liées sur GitHub, exclues de la construction.
- **Thème** : Piccolo, colonne de 64rem (`_static/custom.css`).
- **Figures** : PNG commités, 1200 × 800, 256 couleurs, rendus pyvista hors écran des objets
  construits par les scripts ; matplotlib pour les tracés 2D (fonctions de base, courbure,
  espace des paramètres, temps de calcul).
- **Exemples** : un script par chapitre dans `examples/`, avec `verify()` (assertions sur les
  résultats que le chapitre énonce) et `render(out)` ; `render_all.py` ; les pages citent le
  code par `literalinclude` entre marqueurs `# [nom]` et `# [/nom]`.
- **Tests** : un test pytest rejoue `verify()` de chaque script ; les exemples C++ sont une
  cible doctest de `tests/`, liée comme un projet utilisateur.
- **Référence** : C++ par `doxygenfile`, un en-tête par section, par thème ; Python par une page
  générée par un script à partir d'une liste de noms par thème, commitée, et un test qui la
  compare au module (un nom ajouté, renommé ou retiré fait échouer le test).
- **Limites** : une table par thème, avec la source et le statut face à la cible (CATIA et
  SolidWorks ; « OCCT fait pareil » compte en dessous de la cible).
- **Bindings** : compilés depuis la branche dans `build-doc`, chargés par `PYTHONPATH`, sans
  toucher au `pygbs` de l'environnement.
- **Documents de travail** : inventaire et plan dans `docs/sources/design/`.

## 3. Arborescence proposée

```
docs/
  index.rst                      toctree : sources/geometry/index, sources/brep/index, sources/examples/index
                                 (les doxygenfile de géométrie quittent index.rst pour reference/)
  Doxyfile                       INPUT + ../gbs-mesh ../gbs-io ../inc/topology
  sources/geometry/
    index.md                     accueil : ce que fait la bibliothèque, cible de qualité, versions, organisation
    guide/                       guide d'utilisation (Python d'abord, C++ au chapitre 16)
      01_getting_started.md
      02_curves.md
      03_surfaces.md
      04_conics_and_primitives.md
      05_interpolation.md
      06_approximation.md
      07_building_surfaces.md
      08_editing_and_joining.md
      09_analysis.md
      10_closest_points.md
      11_intersections.md
      12_transformations.md
      13_meshing.md
      14_files.md
      15_plotting.md
      16_cpp.md
    concepts/                    documentation technique : les notions
      basis_and_knots.md
      rational.md
      parametrization.md
      classes_and_types.md
      tolerances.md
      errors_and_execution.md
    algorithms/                  documentation technique : comment chaque thème fonctionne
      evaluation_and_knots.md
      interpolation_and_approximation.md
      lofting_and_gordon.md
      closest_points.md
      intersections.md
      offsets.md
      meshing.md
      export.md
    performance.md               chiffres, machine et configuration, où gbs perd
    limits.md                    limites connues par thème
    bibliography.md              NURBS Book (numéros d'algorithmes) et autres références citées par le code
    reference/
      cpp.md + cpp_<thème>.md    référence C++ par thème (breathe)
      python.md                  référence Python par thème (page générée, testée)
      python_themes.py, make_python_reference.py
    examples/
      _render.py                 rendu des courbes et surfaces (polygone de contrôle, iso, peigne de courbure)
      getting_started.py, curves.py, … (un script par chapitre)
      render_all.py
      cpp/                       exemples C++ compilés et testés
    images/                      PNG commités
python/tests/test_doc_geometry_examples.py
tests/CMakeLists.txt             + cible tests_doc_geometry_examples
```

## 4. Chapitres

Même ordre dans chaque chapitre du guide que dans le guide BREP : ce qu'on veut faire, l'exemple
complet, le résultat rendu, les options, les erreurs possibles, les limites, les liens vers le
concept, l'algorithme et la référence. Les fonctions sans binding Python sont signalées dans le
chapitre et montrées au chapitre 16.

### 4.1 Guide d'utilisation

| Chapitre | Contenu | Figures à rendre |
|---|---|---|
| 1. Getting started | Installation (conda-forge), `import pygbs.gbs as gbs`, dépendances réelles (VTK, libIGES, ipywidgets), une courbe par ses pôles, une courbe par des points, évaluer, dériver, tracer, écrire en IGES | courbe et polygone de contrôle ; courbe interpolée et ses points |
| 2. Curves | `BSCurve{1,2,3}d`, `BSCurveRational`, `BSCfunction` ; pôles, nœuds plats, degré, bornes ; `value`, dérivées ; insertion et retrait de nœud, élévation de degré, `trim`, `reverse`, `changeBounds`, découpe en Bézier ; `LineCurve`, cercles, `CurveTrimmed`, `CurveReversed`, `CurveReparametrized`, `CurveOnSurface`, `CurveOffset` | fonctions de base avec nœud multiple ; polygone avant et après insertion de nœud ; élévation de degré ; décalage 2D d'un profil ; courbe sur surface |
| 3. Surfaces | `BSSurface`, `BSSurfaceRational`, `BSSfunction` ; rangement des pôles (u le plus rapide) ; `isoU`, `isoV` ; dérivées, normale ; opérations sur les nœuds par direction ; `SurfaceOfRevolution` ; `OffsetSurface`, `offset_surface` | surface, filet de pôles et iso ; normales ; surface décalée et son repli |
| 4. Conics and primitives | NURBS exactes : `build_circle`, `build_ellipse`, arcs, `build_cylinder`, `build_cone`, `build_sphere`, `build_torus`, `build_extrusion`, `build_revolution` ; primitives analytiques `Plane`, `CylindricalSurface`, `ConicalSurface`, `SphericalSurface`, `ToroidalSurface`, `LineCurve`, `EllipseCurve` ; les deux conventions de révolution | arc de cercle NURBS avec polygone et poids ; les cinq surfaces élémentaires avec leurs iso et leur repère |
| 5. Interpolation | `interpolate_cn` (points, contraintes `constrPoint`), `interpolate_c1`, `interpolate_c2` ; `KnotsCalcMode` ; paramètres imposés ; surfaces par grille de points | trois paramétrisations sur les mêmes points ; C1 par tangentes contre Cn ; surface interpolée et ses points |
| 6. Approximation | `approx` (points, courbe, tolérance, nombre de pôles), `approx_bound_fixed`, raffinement ; surfaces ; le profil d'aube de `foils_param.ipynb` | profil approché, écart selon le nombre de pôles ; surface approchée et carte d'écart |
| 7. Building surfaces | `loft` (paramétrisation, degré), `gordonbs` (réseau de courbes), extrusion et révolution, pale de turbomachine ; renvoi à *N-sided filling* du guide BREP | loft uniforme contre corde moyennée ; décomposition de Gordon (trois surfaces et leur somme) ; pale |
| 8. Editing and joining | `join`, `join_curves`, `CurveJoin`, `c3_connect`, `extended*` et `extrapolated*`, `split` ; `SurfaceJoin3d` et `join_surfaces` ; mise en forme `move_to_constraints`, `moved_to_point` | raccord C3 et son peigne de courbure ; prolongement interpolé contre exact ; jonction lisse avec pli conservé ; courbe déplacée vers un point |
| 9. Analysis | `length`, `abs_curv` (abscisse curviligne) et son inverse, dérivées par abscisse `d_dm`, discrétisations (uniforme, par flèche, par longueur d'arc), `normal_direction`, boule roulante | points par flèche contre uniformes ; peigne de courbure (C++ pour `curvature_comb`) ; boule roulante entre deux courbes |
| 10. Closest points | `extrema_curve_point`, `extrema_surf_pnt`, `extrema_curve_curve`, `extrema_surf_curve` ; local (Newton) et global (subdivision) ; `solve_coordinate` | projection à deux bassins : minimum local contre global ; distance courbe-surface |
| 11. Intersections | `gbs.intersect.curves`, `curve_surface`, `surfaces` ; résultats (points, portions communes, courbes, contacts tangents) ; `tol`, `angular_tol`, `max_pairs`, `closed_forms` | croisements et recouvrement de deux courbes ; courbe-surface ; cylindres de Steinmetz ; courbe de Viviani ; tangence le long d'une courbe |
| 12. Transformations | `translate`, `rotate`, `scale` et leurs formes `-d` ; limites côté Python (B-splines non rationnelles) ; matrices en C++ | une courbe et ses images |
| 13. Meshing | Maillage structuré : `msh_curves_lattice`, `tfi_mesh`, `elliptic_structured_smoothing`, `make_structuredgrid` ; triangulation contrainte (C++) | treillis de courbes et grille TFI ; grille avant et après lissage ; carré troué triangulé |
| 14. Files | JSON (écrit par `repr()` en Python, lu et écrit en C++ ; schéma, asymétrie), IGES (`IgesWriter`), texte ; nettoyage des nœuds à l'export ; renvois STEP, OBJ, STL au guide BREP | tableau du schéma JSON |
| 15. Plotting | `vistaplot` (`add_curves_to_plotter`, `add_surfaces_to_plotter`, hors écran), `plotlyplot`, rendu VTK bloquant du module, `BsCurveEditor` | les deux mêmes objets par pyvista et par plotly |
| 16. Using the C++ API | En-têtes, `find_package(GBS)`, gabarits `T` et `dim`, alias, `float` et `double` ; modules C++20 et PCH (état réel) ; exécution parallèle et lots (`build_batch`), absente sur macOS ; ce qui n'existe qu'en C++ : loft à épine, `MovingFrame`, `curvature_comb`, `ConstrainedDelaunay`, `nelder_mead`, relecture JSON ; pont OCCT | repère à rotation minimale contre Frenet sur une hélice ; loft à épine |

### 4.2 Documentation technique

| Page | Contenu | Figures |
|---|---|---|
| Concepts : basis and knots | Fonctions de base, vecteur de nœuds plat et forme nœuds + multiplicités, `find_span` (nombre de pôles, intervalle semi-ouvert, extrapolation hors domaine), continuité et multiplicité | fonctions de base de degré 3 ; effet d'un nœud double |
| Concepts : rational | Pôles homogènes, poids en dernière composante, `poles()` contre `polesProjected()` et `weights()`, ordre des arguments | arc de cercle et ses poids |
| Concepts : parametrization | Bornes, `KnotsCalcMode`, reparamétrisation, abscisse curviligne, rangement des pôles de surface, conventions de révolution | même courbe, trois paramétrisations, vitesse le long de u |
| Concepts : classes and types | Hiérarchie `Geom`, `Curve`, `Surface`, B-splines, alias C++ et noms Python par dimension | schéma de la hiérarchie (SVG) |
| Concepts : tolerances | `knot_eps` et les constantes de `gbsconstants.h`, tolérances des intersections et leurs seuils dérivés | — |
| Concepts : errors and execution | Exceptions levées, absence de validation des évaluateurs bruts, exécution parallèle (seuils, identité bit à bit, plates-formes) | — |
| Algorithms (8 pages) | Par thème, l'algorithme, son numéro dans le NURBS Book quand le code le cite, ses décisions, le lien vers la note : A2.1 à A2.3, A3.x, A4.x, A5.x (évaluation et nœuds) ; § 9.2, A9.6, § 9.4 (interpolation, approximation) ; § 10.3, § 10.5.1 (loft, Gordon, reprise des notebooks) ; Newton et subdivision (points les plus proches, `nlopt_removal.md`) ; intersections (`brep2_pr01` à `pr04`, `brep2b`) ; décalages (Farouki-Neff, Maekawa) ; TFI, lissage elliptique, Delaunay contrainte, prédicats de Shewchuk ; `to_nurbs` et A5.8 | boîtes et morceaux de Bézier ; étapes du cheminement ; points de branchement |
| Performance | Bancs rejoués sur cette machine en Release (configuration donnée), chiffres de juin 2026 attribués à leur fichier et à leur date ; où gbs perd | temps selon le degré et le nombre de points (matplotlib) |
| Known limits | Une table par thème | — |
| Bibliography | Références citées par le code, `News.md` et les notes, avec `fichier:ligne` | — |
| Reference | C++ par thème ; Python par thème ; table des symboles C++ sans binding | — |

Environ 60 figures, 3 à 4 Mo.

## 5. Infrastructure

1. **Base de la branche.** Voir la question 1 : `conf.py`, `_static/custom.css`, `Doxyfile`,
   `requirements.txt` et `index.rst` corrigés n'existent que sur `docs/brep-guide`.
2. **Bindings.** `build-doc` en Release avec le cmake de `dev-3.13`, `PYTHONPATH` vers
   `build-doc/python`.
3. **Doxygen.** `INPUT` étendu à `gbs-mesh`, `gbs-io` (hors `step/`, déjà présent), `inc/topology` ;
   espaces `*_detail` exclus, sauf les briques d'`intersect_detail` que `gbs-brep` appelle,
   décrites en prose dans la page d'algorithmes.
4. **`index.rst`.** Les quatorze `doxygenfile` de géométrie passent dans `reference/cpp_*.md` ;
   les trois avertissements que la branche BREP laisse (`index.rst`, clauses `requires`)
   sont à traiter là.
5. **Tests.** `python/tests/test_doc_geometry_examples.py` et la cible
   `tests_doc_geometry_examples`, à côté de ceux du BREP, sans modifier ses fichiers.
6. **Bancs.** Construits dans `bench/build` en Release ; les pilotes Python écrivent dans un
   dossier temporaire, pas dans `bench/python/results_*.md`.
7. **Vérification.** `sphinx-build -W` : aucun avertissement.
8. **Outils.** Tous présents dans `dev-3.13` ; rien à installer.

## 6. Ordre de rédaction et estimation

| Étape | Contenu | Heures de session |
|---|---|---|
| 0 | Infrastructure (§ 5), bindings, `_render.py`, accueil vide qui se construit sans avertissement | 3 |
| 1 | Accueil et chapitre 1 (chaîne complète) ; **arrêt pour relecture** du ton et du style des figures | 2 |
| 2 | Concepts (6 pages, 5 figures) | 6 |
| 3 | Chapitres 2 à 4, algorithmes « evaluation and knots » | 9 |
| 4 | Chapitres 5 à 7, algorithmes « interpolation and approximation », « lofting and Gordon » | 9 |
| 5 | Chapitre 8, algorithmes « offsets » | 5 |
| 6 | Chapitres 9 et 10, algorithmes « closest points » | 6 |
| 7 | Chapitre 11, algorithmes « intersections » | 7 |
| 8 | Chapitres 12 à 15, algorithmes « meshing » et « export » | 8 |
| 9 | Chapitre 16 et exemples C++ compilés et testés | 6 |
| 10 | Performances : bancs rejoués, page et figures | 4 |
| 11 | Limites, bibliographie | 3 |
| 12 | Référence C++ et Python | 5 |
| 13 | Relecture, construction sans avertissement, raccords avec la doc BREP | 3 |
| | **Total** | **76** |

Un commit par étape.

## 7. Questions ouvertes

1. **Base de la branche.** L'infrastructure Sphinx corrigée n'existe que sur `docs/brep-guide`
   (non poussée, 15 commits de retard sur master). Trois voies : (a) recréer
   `docs/geometry-guide` depuis la tête de `docs/brep-guide` et empiler la géométrie dessus ;
   (b) rester sur `origin/master` et refaire la même infrastructure, avec des conflits certains
   à la fusion ; (c) rester sur `origin/master`, n'écrire que des fichiers nouveaux et
   reprendre `conf.py`, `_static`, `Doxyfile`, `requirements.txt` par un cherry-pick des deux
   commits d'infrastructure de la branche BREP. Je recommande (a) : une seule infrastructure,
   aucun conflit, la doc se construit entière dès l'étape 0. Elle demande ton accord, puisque
   c'est partir de la branche BREP.
2. **Fichiers partagés.** Avec (a), je ne touche aux fichiers de la session BREP que pour
   `docs/index.rst` (toctree, retrait des `doxygenfile` de géométrie), `docs/Doxyfile` (`INPUT`)
   et `tests/CMakeLists.txt` (une cible de plus). Tests et scripts de rendu séparés. D'accord ?
3. **Défauts de code trouvés** (inventaire § 2.2 : dérivée seconde de `CurveOnSurface`,
   `moved_to_constraints` de courbe, alias `BSCurve2d_f`, binding `tangential_direction`,
   `pole(i, j)` de surface…). Je recommande de ne pas les corriger dans cette branche : je les
   confirme par une exécution, les liste dans une note à part pour une PR de code, et la doc ne
   montre pas ces fonctions tant qu'elles sont fausses (la page des limites les nomme). L'autre
   voie est de les corriger ici, avec leurs tests, puisque la doc partira de toute façon avec
   une PR de code.
4. **Corrections de texte hors doc.** Exemple du `ReadMe.md` (`interpolate_cn_3d_d`), options
   CMake décrites à l'envers, docstrings fausses (`gbs.length`, `gbs.mult`, `gbs.eval`,
   `gbs.approx`, `gbs.join`), commentaire « absolute curvature » d'`abs_curv`, doc Doxygen de
   `eval_value_decasteljau`. Je recommande de les corriger ici, en commits séparés, texte
   seulement, comme la session BREP l'a fait (sa question 8).
5. **Performances.** Je recommande les deux sources, distinguées : les bancs C++ rejoués ici en
   Release (`bench_eval_compare`, `bench_interp`, `bench_approx`, `bench_extrema`,
   `bench_compare_occt` contre OCCT 8.0.1), en série puisque macOS n'a pas les politiques
   parallèles ; et les chiffres parallèles de juin 2026 (Linux, 64 fils) attribués à leur
   fichier et à leur date. As-tu accès à la machine Linux pour les rejouer, ou restent-ils
   datés ?
6. **Notebooks de théorie.** Je recommande de reprendre leur contenu dans les pages
   d'algorithmes (loft, Gordon, continuité) et le chapitre 6 (profils), avec des scripts testés,
   de laisser les notebooks en place et de les lier, sans ajouter `myst-nb`. L'autre voie est
   de les exécuter dans la construction (`myst-nb`, une dépendance de plus, plotly et pyvista à
   la construction).
7. **Symboles sans binding Python.** Documentés tels quels, listés dans la référence, montrés
   en C++ au chapitre 16, sans toucher aux bindings (comme la question 9 du BREP). D'accord ?
8. **Noms fautifs et doublons** (`extention*`, `build_derivate`, trois `join`, `loftbs` et
   `gordonbs` à côté de `loft`). Je recommande de documenter le nom à utiliser dans le guide, de
   lister les autres dans la référence comme anciens noms, et de proposer les renommages dans
   la note de la question 3.
9. **`inc/topology/`.** L'ancien mailleur en demi-arêtes et sa Delaunay (`tessellations.h`) ne
   servent plus qu'à leurs tests ; `gbs-mesh/cdt.h` les remplace. Je recommande une section de
   référence seulement, qui le dit, et un guide centré sur la TFI, le lissage et
   `ConstrainedDelaunay`.
10. **CUDA et OCCT.** CUDA : un paragraphe qui dit l'état réel (une fonction de base en `float`,
    arrêté en 2023, non installé, hors CI). Pont OCCT : une section du chapitre 16 (conversion
    gbs vers OCCT seulement, option OFF par défaut). D'accord ?
11. **Accueil du site.** Avec la géométrie en première entrée de `index.rst` et le BREP en
    seconde, la page d'accueil devient : Geometry, BREP kernel, Examples. D'accord sur cet
    ordre ?
12. **Liens vers la doc BREP.** Quatre liens à ajouter dans des pages de la session BREP
    (`architecture/booleans.md`, `meshing.md`, `data_exchange.md`, chapitre 9) vers les pages
    de géométrie. Je les signale à la session BREP, ou je les ajoute moi-même à l'étape 13 ?
    Je recommande de les ajouter à l'étape 13, une fois les deux docs sur la même branche.
13. **Notes à valider.** `base_utilities.md` et `nelder_mead.md` portent « Statut : À valider ».
    Je m'appuie dessus telles quelles, ou tu les valides d'abord ?
