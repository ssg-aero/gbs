# Inventaire de la partie géométrique de gbs pour sa documentation

| | |
|---|---|
| Objet | Inventaire des fonctions de gbs hors noyau BREP (fonctions de base, courbes, surfaces, construction, interpolation, approximation, analyse, extrema, intersections, maillage, entrées-sorties, rendu, pont OCCT) et de leurs bindings Python, préalable à la documentation publique |
| État | `origin/master` au commit 3eaf9ae (après la PR #244), le 2026-11-23 |
| Statut | Validé le 2026-11-23 avec le plan (`geometry_doc_plan.md`) |
| Sources | En-têtes lus en entier ; tests C++ et Python lus par cas (noms, commentaires, assertions, extraits) ; bindings ; notes de `docs/sources/design/` ; `News.md`, `ReadMe.md`, `bench/` ; notebooks de `docs/sources/theory/` |
| Pendant | `brep_doc_inventory.md` et `brep_doc_plan.md` (branche `docs/brep-guide`) pour le noyau BREP |

Chaque ligne des tableaux thématiques donne la signature courte, `fichier:ligne`, l'algorithme de
référence quand le code, `News.md`, une note ou un audit de `bench/` le nomme, les tests C++
(cas doctest), les tests Python, le nom exposé en Python (« — » : non exposé) et la note de
conception. Ce qui est marqué « (déduit) » vient de la lecture du code, sans exécution : rien
n'a été compilé ni lancé pour cet inventaire, sauf l'introspection du `pygbs` installé.

## 1. Vue d'ensemble

| Thème | En-têtes | Notes de conception | Tests C++ | Tests Python | Illustration existante |
|---|---|---|---|---|---|
| A. Bases numériques | `basisfunctions.ixx`, `knotsfunctions.ixx`, `math.ixx`, `vecop.ixx`, `gbs/modules/`, `gbsconstants.h`, `gbslib.h`, `exceptions.h`, `execution.h`, `quadrature.h`, `polestools.h`, `minimize.h` | `base_utilities.md`, `nelder_mead.md` ; audits `bench/NURBS_AUDIT.md`, `PARALLEL_AUDIT.md`, `COMPILE_AUDIT.md` | `tests_basisfunctions`, `_knotsfunctions`, `_maths`, `_vecop`, `_minimize`, `_parallel_eval`, `_batch_build` | presque rien (`dist`, `build_simple_mult_flat_knots`, `KnotsCalcMode`) | aucune |
| B. Courbes, surfaces, géométrie exacte, transformations | `bscurve.h`, `bssurf.h`, `curve*.h` (11), `surfaceofrevolution.h`, `offsets.h`, `bselementary.h`, `primitives.h`, `transform.h`, `transformpoints.h` | `base_utilities.md` (normale), `step_p1_primitives.md`, `brep4_pr03_offset_surfaces.md` (non relues ici) | `tests_bscurve`, `_bssurf`, `_curves`, `_surfaces`, `_curve_derivatives`, `_surface_derivatives`, `_checkcurves`, `_offsets`, `_bselementary`, `_primitives`, `_transform` | `test_BSCurve.py`, `test_BSSurface.py`, `test_BSCFunction.py`, `test_CurveOnSurface.py`, `test_elementary.py`, `test_primitives.py` | `img/` : `curves_on_surface.png`, `offset2d.png`, `foil_offset.png` (captures de 2020-2022, sans script) ; `NURBS_circle_arc.gif` orpheline |
| C. Construction, interpolation, approximation, outils | `bscbuild.h`, `bssbuild.h`, `loft/` (3), `nsided.h`, `movingframe.h`, `bscinterp.h`, `bssinterp.h`, `bscapprox.h`, `bssapprox.h`, `bsctools.h`, `bsstools.h`, `bscshaping.h`, `bssshaping.h`, `bssjoin.h` | `brep6_pr02_nsided.md`, `brep4_pr01ter_join_bsplines.md` ; audits `INTERP_AUDIT.md`, `APPROX_AUDIT.md` ; notebooks `theory/` (4) | `tests_bscbuild`, `_bssbuild`, `_nsided`, `_movingframe`, `_bsinterp`, `_approx`, `_bscapprox`, `_bsctools`, `_bssurftools`, `_curves_shapping`, `_surfaces_shapping`, `_bssjoin`, `_foils` | `test_BSCinterp.py`, `test_BSCurveTools.py`, `test_shaping.py`, `test_nsided.py` | `img/` : `loft.png`, `pointSurfInterp.png`, `surf_approx.png`, `foilApproximation.png`, `SurfaceExtension.png`, `blade1.png` ; notebooks sans sortie enregistrée |
| D. Analyse, extrema, intersections | `bscanalysis.h`, `bssanalysis.h`, `extrema.h`, `intersect/` (11) | `nlopt_removal.md`, `nlopt_pr01` à `pr03`, `brep_palier2.md`, `brep2_pr01` à `pr04`, `brep_palier2bis.md`, `brep2b_pr03` à `pr07`, `pr09` à `pr11`, `pr13` à `pr15`, `brep4_pr01bis` | `tests_bscanalysis`, `_bssanalysis`, `_extrema`, `_intersect_curves`, `_intersect_curve_surface`, `_intersect_surfaces`, `_intersect_marching` | `test_intersect.py` | `img/curve_surface_intersection.png` (ancienne API) |
| E1. Maillage | `gbs-mesh/` (`tfi.h`, `smoothing.h`, `cdt.h`, `mshedge.h`), `inc/topology/` (13) | `brep3_pr02_cdt.md` | `tests_mesh`, `_mesh_cdt`, `_halfedgemesh`, `_topo_halfEdgeMeshData`, `_baseIntersections` | `test_mesh.py`, `test_smoothing.py` | aucune |
| E2. Entrées-sorties | `gbs-io/` : `json.h`, `fromjson.h`, `tojson.h`, `fromtext.h`, `print.h`, `real_format.h`, `files.h`, `iges.h`, `obj.h`, `to_nurbs.h`, `knot_cleanup.h` | `base_utilities.md`, `export_knot_cleanup.md`, `io_obj_polygon_mesh.md` | `tests_oi`, `_tojson`, `_files`, `_io_obj`, `_knot_cleanup` | `test_json.py` | aucune |
| E3. Rendu et tracé | `gbs-render/` (7), `python/vistaplot.py`, `plotlyplot.py`, `vtkplot.py`, `bsCurveEditor.py` | aucune | exemples `gbs-render/examples` (non testés) | aucun test d'image | la galerie de la CI est entièrement BREP |
| E4. Pont OCCT | `gbs-occt/` (option `GBS_USE_OCCT_UTILS`, OFF) | aucune hors BREP | `gbs-occt/tests` (tâche CI Linux, OCCT 7 et 8) | pas de binding | aucune |
| E5. CUDA | `gbs-cuda/basisfunctions.cuh` | aucune | `.cu` sans `add_test` | — | aucune |
| F. Transverse | `bench/`, `News.md`, `ReadMe.md`, `img/`, `python/` (structure du module), `docs/`, CI | | | | |

Le module Python `gbs` (hors `gbs.brep`) compte 213 noms à plat (83 classes, 126 fonctions,
4 énumérations) et un sous-module `gbs.intersect`. Tout est en `double`. Le `pygbs` installé
dans `dev-3.13` date du 19 nov. 2026 et n'a pas `fill_n_sided` : les exemples demanderont des
bindings recompilés depuis la branche, chargés par `PYTHONPATH` (comme l'a fait la session BREP).

## 2. Constats transverses

Ceux qui pèsent sur le plan. Le détail et les sources sont dans les sections « Limites connues »
et « Points d'attention pour la doc » de chaque thème.

### 2.1 Aucune illustration reproductible

Les treize images de `img/` sont des captures de 2020-2022, sans script. `gallery.py`,
`gbs_examples.py`, `test_examples.py` et `test_notebooks.py` ne couvrent que le BREP. Les quatre
notebooks de `docs/sources/theory/` n'ont pas de sortie enregistrée, ne sont ni dans la CI ni
dans `index.rst` ; `gordon.ipynb` et `loft.ipynb` refont la construction à la main sans appeler
`gbs.gordonbs` ni `gbs.loft`. Toutes les figures de la documentation sont à produire.

### 2.2 Défauts trouvés à la lecture

Vérifiés par relecture du passage (pas par exécution) :

| Défaut | Source | Testé ? |
|---|---|---|
| `CurveOnSurface::value(u, 2)` : `d2u_ * D1U + d2u_ * D1V`, le second facteur devrait être `d2v_` | `gbs/curveonsurface.h:57` | non |
| `moved_to_constraints` (courbe) calcule `constraints_delta` puis passe `constraints` à `moved_to_constraints_delta` ; la version surface est correcte | `gbs/bscshaping.h:146-155` | non ; exposé en Python |
| `BSCurve2d_f` est précédé d'une ligne `template <typename T, size_t dim>` orpheline | `gbs/bscurve.h:827` | non |
| `gbs.tangential_direction` (2D et 3D) est lié à `gbs::normal_direction` | `python/gbsbind.cpp:659-664` | non |
| `BSSurfaceGeneral::pole(i, j)` calcule `j + i * nPolesU`, à l'inverse du rangement `i + nPolesU * j` | `gbs/bssurf.h:680` | non |
| `approx(crv, u1, u2, …)` ignore `u1` et `u2` (commentaire du code) | `gbs/bscapprox.h:468` | — |
| `ReadMe.md:42` appelle `gbs.interpolate_cn_3d_d`, qui n'existe pas (`gbs.interpolate_cn`) | `ReadMe.md:42`, `python/gbsBindInterpCurve.h:15` | — |

Relevés par les lots de lecture, à confirmer par une exécution avant d'en parler dans la doc :
`max_coordinate` et `min_coordinate` n'utilisent pas leur paramètre de coordonnée
(`extrema.h:247-282`) ; `Circle::setR` ne change pas la géométrie ; `Circle3d(r, ax1)` correct
seulement pour un axe de coordonnées ; `CurveComposite::value` sous la borne basse ;
`scaled_weights` ignore `mean_value` ; `factorial` en `int` (13!) ; `gbs.project_points`,
`gbs.rotate(pt, …)`, `gbs.scale(pt, …)` sans effet en Python (copie pybind11) ; `n_max_pts`
non transmis par `gbs.discretize_curve` ; code non instanciable (`transform(…, Matrix4)`,
`CurveOffset::changeBounds`, `info()` d'une surface rationnelle) ; quatre défauts dans
`vistaplot.py` et `plotlyplot.py` ; docstrings fausses (`gbs.length`, `gbs.eval` rationnel,
`gbs.mult`, `gbs.approx`, `gbs.join` de surfaces, `compute_rolling_ball`).

### 2.3 Noms et API

- Faux amis : `abs_curv` est l'abscisse curviligne (son commentaire dit « absolute
  curvature ») ; `eval_value_decasteljau` n'est pas de Casteljau (A2.2 et A2.3).
- Fautes dans des noms publics : `extention*`, `build_derivate`, `adimensionnal`,
  `get_constrain`, `abs_curv_adaptive_discretzation`, et dans `gbs-occt` `etrema_CS`,
  `funtionsforsolver.h`, `discetize.h`.
- Familles en double : trois jonctions (`join`, `join_curves` et `join_surfaces`, ancien `join`
  de surfaces), deux prolongements (`extended*` interpolé, `extrapolated*` exact), une quinzaine
  de surcharges d'`approx`, trois `remove_knot`, deux `multiplicity` aux arguments inversés,
  trois familles de cercles, deux de droites (`Line` infinie, `LineCurve` bornée), deux
  conventions de révolution (`SurfaceOfRevolution` : v est l'angle ; `build_revolution` : u est
  l'angle), deux Delaunay contraintes (`gbs-mesh/cdt.h` remplace `inc/topology/tessellations.h`).
- Ordre des arguments différent entre `BSCurveRational` (pôles, nœuds, poids) et
  `BSSurfaceRational` (pôles, poids, nœuds).

### 2.4 Bindings Python

Non exposés, entre autres : `find_span`, `nelder_mead` (choix de `nelder_mead.md` § 5),
`integrate_kronrod`, `CurveComposite`, `insertKnots`, les matrices de transformation, le loft à
épine, `loft_approx`, `MovingFrame`, `extrapolated` de courbe, `cn_connect`, `c2_connect`,
`refine_approx`, l'approximation de surface sur grille, `curvature`, `curvature_comb`,
`area_properties`, `ConstrainedDelaunay`, la lecture JSON, les constantes de tolérance.
`gbs.intersect` et l'OBJ polygonal (`PolygonMesh`, `read_obj`, `write_obj`, rangés dans
`gbs.brep`) sont liés dans les fichiers de bindings du BREP. Docstrings : 106 fonctions sur 126,
11 classes sur 83, aucune classe B-spline ; `import pygbs` exige `ipywidgets`, le module compilé
exige VTK et libIGES.

### 2.5 Performances

Tous les chiffres existants datent de juin 2026 (Linux x86-64, 64 fils, clang, OCCT 8.0.0), sauf
ceux du retrait de NLopt (oct. 2026, Apple M5 Max, `nlopt_removal.md` § 9). Aucun banc pour les
intersections, le loft, Gordon, la TFI, les entrées-sorties. Sur macOS, la libc++ n'a pas les
politiques d'exécution parallèle : `GBS_PAR_EXEC` est vide, les gains « en masse » ne s'y
reproduisent pas, et `bench_parallel.cpp` ne s'y compile pas tel quel. gbs perd sur deux
points : élévation de degré (OCCT 1,84 fois plus rapide) et évaluation Python en lot (scipy 1,6
à 2,4 fois plus rapide). `bench/python/compare_*.py` réécrivent des fichiers suivis par git.

### 2.6 Infrastructure

Sur master, la documentation ne se construit pas : `conf.py` pointe sur `_static`, `_templates`
et `../doxygen`, absents ; `requirements.txt` ne contient que `breathe` ; `GBS_BUILD_DOC` est
OFF dans la CI. La branche `docs/brep-guide` corrige tout cela (MyST, Piccolo, `_static`,
Doxyfile, exclusion de `sources/design`) : la documentation de géométrie dépend de ces
corrections. `docs/index.rst` déverse par `doxygenfile` quatorze en-têtes de géométrie ; les
trois avertissements Sphinx restants de la branche BREP en viennent (`index.rst`, clauses
`requires` de `bssurf.h` et `bscurve.h`). Outils présents dans `dev-3.13` : sphinx 8.2.3,
breathe 5.1.0, myst-parser 5.2.0, piccolo-theme 0.24.0, doxygen 1.18.0, pyvista 0.49.0,
matplotlib 3.11.2, plotly 7.1.0. Absents : myst-nb, nbsphinx.

### 2.7 Notes « À valider »

`base_utilities.md` et `nelder_mead.md` portent encore « Statut : À valider ».
`nlopt_pr02_analysis.md` § 2.2 décrit la boule roulante par changement de signe alors que le
code minimise ρ(q) (`bscanalysis.h:940`). `bench/NURBS_AUDIT.md` est la meilleure table
algorithme vers fonction du dépôt, mais ses numéros de ligne sont périmés et il dit le § 10.3
ouvert alors que la v0.5.0 le corrige.

## 3. Zones frontières avec la documentation BREP

La géométrie est décrite dans la documentation de géométrie ; la documentation BREP y renvoie.

| Sujet | Ce que la doc BREP contient déjà (`docs/brep-guide`) | Ce que la doc de géométrie décrit | Raccord |
|---|---|---|---|
| `gbs/intersect/` | `architecture/booleans.md` : « They rest on the intersections of `gbs/intersect` », sans les décrire | les algorithmes (subdivision, formes fermées, cheminement, points de branchement, tangences), `gbs.intersect` en Python, les briques internes `intersect_detail` que `gbs-brep` appelle (table au thème D) | lien de `booleans.md` vers la page d'algorithmes ; à proposer à la session BREP |
| `gbs/nsided.h` | guide chapitre 9 (usage complet de `fill_n_sided`), `architecture/fillets.md`, `reference/cpp_blends.md` (`doxygenfile nsided.h`) | rien de plus côté usage : un renvoi au chapitre 9 depuis le chapitre des surfaces construites | un seul `doxygenfile nsided.h` dans toute la doc (il est chez le BREP) |
| `primitives.h`, `bselementary.h` | usage par les prismes, révolutions, STEP | les classes (`Plane`, `CylindricalSurface`…), leurs paramétrisations, les NURBS exactes des coniques et des quadriques | `doxygenfile` chez la géométrie ; les sortir de `index.rst` |
| `gbs-mesh/cdt.h` | `architecture/meshing.md` : rôle dans le maillage des faces | `ConstrainedDelaunay` seule (C++), prédicats exacts | lien réciproque |
| `gbs-io/obj.h`, `mesh_writer.h` | guide chapitre 11 (binding dans `gbs.brep`) | un renvoi | aucun doublon |
| `to_nurbs.h`, `knot_cleanup.h` | `architecture/data_exchange.md` (approximation à l'export, A5.8) | le nettoyage des nœuds comme outil de géométrie (C++) | lien réciproque |
| `offsets.h`, `bssjoin.h`, `loft_pieces`, `extrapolated_v_by_lengths` | utilisés par `offset_face`, `unify`, les coques | les fonctions de géométrie | lien réciproque |
| STEP de géométrie seule | lecteur et écrivain | rien : aucune fonction ne lit ni n'écrit un fichier de géométrie sans topologie | renvoi au chapitre 11 du BREP |
| `docs/index.rst`, `conf.py`, `Doxyfile`, `requirements.txt`, `tests/CMakeLists.txt` | modifiés par `docs/brep-guide` | une entrée de toctree, des `INPUT` Doxygen (`gbs-mesh`, `gbs-io`, `inc/topology`) | voir la question 1 du plan |

## Thème A : Fonctions de base, nœuds, mathématiques, exécution, minimisation

Socle sur lequel reposent les courbes et surfaces : fonctions de base B-spline et évaluateurs bruts (pôles + nœuds plats), opérations sur les vecteurs de nœuds (insertion, retrait, élévation et réduction de degré, découpe), petites mathématiques (`make_range`, binôme), opérateurs sur `std::array`, constantes de réglage, politique d'exécution parallèle, quadrature, outils de pôles et minimisation Nelder-Mead. Tout est dans `namespace gbs`, gabarits sur `T` (flottant) et `dim`.

Convention des renvois : les numéros de ligne sont ceux du commit 3eaf9ae. Les tests C++ sont écrits `TEST(suite, nom)` par le shim `testing/doctest_gtest.hpp` ; ils sont cités « suite.nom ».

### Comment un utilisateur inclut ou importe (CMake, modules, PCH)

| Sujet | Source | Constat |
|---|---|---|
| Cible CMake | `CMakeLists.txt:176-191` | `gbs` est une bibliothèque `INTERFACE` (en-têtes seuls) liée à `Eigen3::Eigen`, `Boost::boost` et, sous UNIX, `TBB::tbb`. Exportée dans `GBSTargets.cmake` sous l'espace `GBS::`. |
| Paquet installé | `CMakeLists.txt:395-422`, `cmake/GbsConfig.cmake.in` | `find_package(GBS)` ; le fichier de config cherche Eigen3, Boost, libIGES, TBB (UNIX), VTK si rendu. News.md l. 215 : `find_package(GBS 0.5)` porte la version. |
| Standard | `CMakeLists.txt:6-8,1` | C++23 exigé, CMake >= 3.28. |
| Inclusion classique (défaut) | `gbs/bscurve.h:3-13`, `gbs/basisfunctions.ixx:11-14` | `#include <gbs/bscurve.h>` suffit : il inclut `vecop.ixx`, `math.ixx`, `basisfunctions.ixx`, `knotsfunctions.ixx`. Les `.ixx` sont de simples en-têtes (`#pragma once`), pas des unités de module. On peut aussi les inclure directement (`#include <gbs/math.ixx>`, cf. `tests/tests_maths.cpp:9`). |
| Modules C++20 (option) | `CMakeLists.txt:148,193-228`, `GBSCoreModulesConfig.cmake`, `GBSModuleConfigFunction.cmake`, `gbs/modules/*.cppm` | `-DGBS_USE_MODULES=ON` (défaut `OFF`) définit `GBS_USE_MODULES`, active le scan des modules et construit 4 bibliothèques : `GBS::vecop`, `GBS::math`, `GBS::basis_functions`, `GBS::knots_functions`. Les unités `.cppm` posent `export module <nom>;`, définissent `GBS_MODULE_EXPORT export` puis incluent le `.ixx`. Côté utilisateur : `import vecop; import math; import basis_functions; import knots_functions;` (cf. `tests/tests_basisfunctions.cpp:8-11`). `math` réexporte `vecop` (`gbs/modules/math.cppm:10`). |
| Noms de modules | `gbs/modules/*.cppm` | `vecop`, `math`, `basis_functions`, `knots_functions` : noms courts, sans préfixe `gbs.` (risque de collision avec un autre module `math`). |
| Limites des modules | `CMakeLists.txt:193-201`, `GBSModuleConfigFunction.cmake:27-33`, `bench/COMPILE_AUDIT.md` § 6, `.github/workflows/ci.yml:266,283,431` | Désactivés d'office sur Apple (avertissement CMake). Scan exigé : Clang > 18, GCC > 14 ou MSVC. Verdict de l'audit : « No-go » pour une migration ; POC validé sous Linux/clang 20 seulement, pas sous Windows ni macOS. La CI configure partout `-DGBS_USE_MODULES=OFF` : le mode modules n'est pas testé en CI. |
| En-têtes précompilés | `CMakeLists.txt:149,255-284`, `gbs/gbs_pch.h`, `tests/CMakeLists.txt:35-37` | `-DGBS_USE_PCH=ON` (défaut `OFF`) : PCH partagé des 4 en-têtes de base + STL + Eigen pour les exécutables de test. `gbs_pch.h` dit lui-même qu'il ne doit pas être inclus par du code client ; la cible `gbs_pch_base` liste les en-têtes sans passer par ce fichier. |
| Macro d'export | `gbs/gbslib.h:3-17` | `GBS_EXPORT`, `GBS_IMPORT` (dllexport sous Windows, vide ailleurs). Sans usage pour le cœur header-only. |
| `tests_system_macros` | `tests/tests_system_macros.cpp`, `tests/CMakeLists.txt:61` | Garde-fou de compilation : les en-têtes (BREP, STEP, IGES) compilent après les macros `minor`, `major`, `makedev` de la libc. Hors PCH. Ne concerne ce thème que par le principe (ne pas nommer une fonction comme une macro système). |

### Types et constantes (`gbs/gbslib.h`, 81 l. ; `gbs/gbsconstants.h`, 149 l. ; `gbs/exceptions.h`, 26 l. ; namespace `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `point<T,dim>` = `std::array<T,dim>` ; `points_vector<T,dim>` = `std::vector<point>` ; `ax1` (2 points), `ax2` (3 points) ; alias `points_vector_{2,3,4}d_{f,d}` | `gbslib.h:27-41` | — | utilisés partout | — | conversion automatique liste Python <-> `std::array` (pybind11 stl) | — |
| `tuple_for_each(tpl, f)` : applique `f` à chaque élément d'un tuple | `gbslib.h:55` | — | — (utilisé par `gbs-render`) | — | — | — |
| `conditional_dereference(arg)` : déréférence si pointeur | `gbslib.h:73` | — | — (utilisé par `bssbuild.h`) | — | — | — |
| `knot_eps<T>` = 100 × epsilon machine (2,2e-14 en `double`, 1,2e-5 en `float`) : deux nœuds ou paramètres plus proches sont égaux | `gbsconstants.h:28` | — | `tests_knotsfunctions.change_bounds_ends_exact`, `tests_basis_functions.eval_span` | — | — | News.md l. 50-52 |
| `bspline_stack_max_degree` = 24 : degré maximal des évaluateurs sans allocation | `gbsconstants.h:55` | — | — (chemin de repli non testé, voir Limites) | — | — | `bench/REPORT.md` « issue #30 » |
| `parallel_min_size` = 1000 (variable globale modifiable) : seuil de `transform_threshold` | `gbsconstants.h:91` | — | `tests_parallel_eval.*` | — | — | `bench/PARALLEL_AUDIT.md` « Threshold » |
| `parallel_batch_min_size` = 8 (variable globale modifiable) : seuil de `build_batch` | `gbsconstants.h:107` | — | `tests_batch_build.*` | — | — | `bench/PARALLEL_AUDIT.md` « #91 » |
| Autres constantes du fichier (hors thème, à renvoyer aux thèmes concernés) : `extrema_tol` 1e-6, `delaunay_tol` 1e-10, `approx_dev_max` 1e-3, `approx_dev_avg` 1e-4, `approx_max_iter` 200, `approx_min_span_fraction` 0,33, `approx_sample_count` 30, `approx_max_sample_points` 5000, `default_poles_per_degree` 2, `bs_conversion_dev` 0,01, `bs_conversion_np` 100, `bs_conversion_degree` 5, `loft_v_degree_max` 3, `interp_sparse_threshold` 100, `approx_sparse_threshold` 100, `interp_band_max_growth` 1e4, `brep_*` | `gbsconstants.h:36-148` | — | — | — | — | News.md l. 228 (#38) |
| `OutOfBoundsEval<T>` : dérive de `std::domain_error`, message « Eval u out of bounds [a, b] » | `exceptions.h:8` | — | — (levée par `bscurve.h`, `bssurf.h`) | — | traduite en `ValueError` (règle pybind11 pour `std::domain_error`) | — |
| `BRepError` : hors périmètre (BREP) | `exceptions.h:21` | — | — | — | `gbs.brep.BRepError` (`gbsBindBrep.cpp:104`) | — |

### Opérateurs vectoriels (`gbs/vecop.ixx`, 339 l. ; module `vecop` ; namespace `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `a + b`, `a += b`, `a - b`, `a - s`, `s - a` sur `std::array<T,dim>` | `vecop.ixx:17-73` | — | `tests_vecop.sum` | — | `gbs.add`, `gbs.sub` (2D, 3D, `gbsbind.cpp:101-108`) | pas de moins unaire en C++ ; Python a `gbs.neg` (`-1.*v`) |
| `cross(a,b)` et `a ^ b` : 3D rend un vecteur, 2D rend `std::array<T,1>`, 1D rend `{0}` | `vecop.ixx:76-113` | — | `tests_vecop.cross_product` (3D seul) | — | `gbs.cross` (3D seul, `gbsbind.cpp:111`) | — |
| `a * b` : produit scalaire | `vecop.ixx:116` | — | `tests_vecop.dot_product` | — | `gbs.dot` (2D, 3D) | — |
| `a * s`, `s * a`, `a / s` ; `vector<array> / vector<T>` terme à terme | `vecop.ixx:127-162` | — | `tests_vecop.scale`, `tests_vecop.coef_div` | — | `gbs.mult(s, v)` (2D, 3D) ; pas de division | voir Limites (`a / entier`) |
| `sq_norm`, `norm` | `vecop.ixx:165-178` | — | indirect (`tests_vecop.norms` teste les distances) | — | `gbs.norm` (2D, 3D) | — |
| `angle(v1, v2)` : 3D non signé `atan2(|v1^v2|, v1.v2)` dans [0, pi] ; 2D signé dans ]-pi, pi] | `vecop.ixx:181-192` | — | `tests_vecop.angle` (3D seul) | — | `gbs.angle` (2D, 3D) | — |
| `sq_distance`, `distance` | `vecop.ixx:195-205` | — | `tests_vecop.norms` | `test_BSCurve.py::test_methods` et nombreux autres | `gbs.dist` (nom différent ; 2D, 3D) | — |
| `length(pts)` : longueur d'une ligne polygonale | `vecop.ixx:208` | — | `tests_vecop.lentgh` | — | — (`gbs.length` est la longueur d'une courbe, autre fonction) | — |
| `delta(v)` : différences successives ; `delta(v1, v2)` : `v2 - v1` terme à terme | `vecop.ixx:219-246` | — | `tests_vecop.delta` (1re forme) | — | — | — |
| `adim(array&)`, `normalize(array&)` : normalisent en place ; `normalized(array)` : copie normée | `vecop.ixx:261-297` | — | — | — | `gbs.adim(v)` rend une copie normée (`gbsbind.cpp:125`), sémantique différente du C++ | doublon `adim`/`normalize` |
| `adim(std::vector<T>&)` | `vecop.ixx:249` | — | — | — | — | suspect, voir Limites |
| `blend(v, b, r, v_start, v_end, b_start, r_start)` : `r_k = (1-b_k) v_k + b_k v_{k+1}` | `vecop.ixx:301` | — | — | — | — | les paramètres `v`, `b`, `r` ne servent pas |
| `vector_of_doubles(l)` : conversion d'un conteneur en `std::vector<double>` | `vecop.ixx:331` | — | — | — | — | aucun appelant dans le dépôt |

### Mathématiques (`gbs/math.ixx`, 231 l. ; module `math` ; namespace `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `sgn(val)` : -1, 0 ou 1 | `math.ixx:21` | — | — | — | — | aucun appelant trouvé |
| `kronecker<L>(i, j)` | `math.ixx:26` | — | — (utilisé dans `tests_mesh.cpp:45`) | — | — | — |
| `radians(deg)`, `degrees(rad)` | `math.ixx:32-41` | — | `tests_math.angle_conversion` | — | — | — |
| `factorial(n)` : récursif, 1 pour n <= 1 | `math.ixx:44` | — | `tests_math.factorial` | — | — | dépassement entier, voir Limites |
| `binomial_law<T,L>(n, k)` : n! / (k! (n-k)!) | `math.ixx:57` | — | `tests_math.binomial_law` | — | — | repose sur `factorial` |
| `make_range(v1, v2, n)` : n valeurs régulières, `v1 + (v2-v1) i/(n-1)` arrondi une fois, bornes exactes ; accepte un `point` (coordonnée par coordonnée) ; surcharge `make_range(array<T,2> bounds, n)` | `math.ixx:95,192` | — | `tests_math.make_range`, `tests_math.make_range_without_drift` | — | — | `base_utilities.md` § 3.5 et 5 ; News.md l. 53 |
| `make_range(u1,u2,v1,v2,nu,nv)` : grille de paires, `v` en boucle interne (indice `j + nv*i`) ; variante 3D en triplets ; variantes à bornes en `std::array` | `math.ixx:112-169` | — | `tests_math.make_range`, `make_range_without_drift` | — | — | `base_utilities.md` § 8 point 7 |
| `make_range(v1, v2)` : suite d'entiers `v1..v2` inclus | `math.ixx:172` | — | — | — | — | lève si moins de 2 valeurs |
| `newton_solve<T>` (lambda gabarit) : résout `func(u) = p` par un pas de type Newton sur la distance | `math.ixx:198` | — | — | — | — | aucun appelant ; défaut, voir Limites |
| `det(array<T,4>)` : déterminant 2x2 rangé par lignes | `math.ixx:226` | — | — (utilisé par `extrema.h`, gbs-brep) | — | — | — |

### Fonctions de base et évaluateurs bruts (`gbs/basisfunctions.ixx`, 1104 l. ; module `basis_functions` ; namespace `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `basis_function(u, it, p, last)` : N_{i,p}(u) par récurrence de Cox-de Boor sur itérateurs de nœuds plats | `basisfunctions.ixx:34` | NURBS Book Éq. 2.5 (`bench/NURBS_AUDIT.md`, ch. 2) | `tests_basis_functions.eval_basis` | — | — | coût exponentiel en p (`bench/REPORT.md` § 3) |
| `basis_function(u, it, p, d, last)` et `basis_function(u, i, p, d, k)` : dérivée d'ordre d ; 0 si d > p | `basisfunctions.ixx:79,325` | NURBS Book Éq. 3.8 (`NURBS_AUDIT.md`) | `tests_basis_functions.eval_span`, `eval_at_last_knot` (référence indépendante) | notebook `docs/sources/theory/loft.ipynb` | `gbs.basis_function(u, i, p, d, k)` (`gbsbind.cpp:143`) | sert de vérité terrain aux tests |
| `basis_funcs(i, p, u, k, N)` : les p+1 fonctions non nulles de l'intervalle i ; deux surcharges (`std::vector<T>&` avec allocations, `T*` sur la pile) | `basisfunctions.ixx:110,141` | NURBS Book A2.2 (commentaire l. 134) | `tests_basis_functions.basis_funcs` | — | — | la version pointeur exige p <= 24 |
| `ders_basis_funs(i, p, n, u, k, ders)` : toutes les dérivées 0..n des p+1 fonctions non nulles, tableau (n+1) x (p+1) par lignes | `basisfunctions.ixx:171` | NURBS Book A2.3 (commentaire l. 162) | indirect : `tests_basis_functions.eval_at_last_knot`, `eval_degree_0_and_1` | — | — | exige p <= 24 ; facteur p!/(p-k)! gardé en flottant |
| `basis_ders(i, p, d, u, k, Nd)` : dérivée d'ordre d seule (A2.2 si d = 0, A2.3 sinon) | `basisfunctions.ixx:254` | NURBS Book A2.2 / A2.3 (commentaire l. 249) | indirect (évaluateurs) | — | — | — |
| `find_span(n, p, u, k)` : itérateur sur l'intervalle s tel que `k[s] <= u < k[s+1]` ; `n` = nombre de pôles | `basisfunctions.ixx:268` | NURBS Book A2.1 (commentaire l. 270) | `tests_basis_functions.eval_span`, `find_span_out_of_domain_below`, `eval_span_perf` | — | — | News.md l. 197 (#42/#46) |
| `find_span_range(n, p, u, k)` : paire (i-p, i) des pôles actifs | `basisfunctions.ixx:303` | — | — | — | — (`gbs.find_span_range` est une autre fonction, `bscshaping.h`) | homonymie |
| `eval_value_decasteljau(u, k, poles, p, d=0, use_span_reduction=true)` : point ou dérivée d d'une courbe | `basisfunctions.ixx:344` | NURBS Book A3.1 (`NURBS_AUDIT.md`), noyau A2.2/A2.3 | `tests_basis_functions.eval_at_last_knot`, `eval_degree_0_and_1`, `eval_value_deboor_cox` ; `tests_knotsfunctions.insert_knots` | — | `gbs.eval(u, knots_flat, poles, degree, derivative=0, use_span_reduction=True)` en 1D, 2D, 3D (`gbsbind.cpp:158-194`) | nom trompeur, voir Points d'attention |
| `eval_ders_decasteljau(u, k, poles, p, n, CK)` : dérivées 0..n d'une courbe en une passe | `basisfunctions.ixx:398` | NURBS Book A3.2 (`NURBS_AUDIT.md`) | `tests_basis_functions.eval_at_last_knot` | — | — | `bench/REPORT.md` « one-pass derivatives » |
| `eval_rational_ders(u, k, poles, p, n, CK)` : dérivées 0..n d'une courbe rationnelle | `basisfunctions.ixx:453` | NURBS Book A4.2 (commentaire l. 444) | — dans les tests du thème (cité : `tests_curve_derivatives.derivatives_match_per_order_value_rational`, `bench/REPORT.md`) | — | — | repli par ordre si n > 24 |
| `eval_value_decasteljau(u, v, ku, kv, poles, p, q, du=0, dv=0)` : point ou dérivée mixte d'une surface | `basisfunctions.ixx:778` | NURBS Book A3.5 (`NURBS_AUDIT.md`) | `tests_basis_functions.eval_surf`, `eval_at_last_knot` | — | `gbs.eval(u, v, ku, kv, poles, degreeU, degreeV, du=0, dv=0)` en 1D, 2D, 3D (`gbsbind.cpp:236-275`) | pôles rangés `i + n_polesU * j` |
| `eval_ders_decasteljau(u, v, ..., nu, nv, SKL)` : dérivées mixtes jusqu'à (nu, nv), tableau `SKL[ku*(nv+1)+kv]` | `basisfunctions.ixx:494` | NURBS Book A3.6 (`NURBS_AUDIT.md`) | `tests_basis_functions.eval_at_last_knot` | — | — | — |
| `eval_rational_ders(u, v, ..., nu, nv, SKL)` : dérivées mixtes d'une surface rationnelle | `basisfunctions.ixx:570` | NURBS Book A4.4 RatSurfaceDerivs (commentaire l. 559) | — dans les tests du thème (cités par `NURBS_AUDIT.md` : `tests_surface_derivatives.rational_*`) | — | — | News.md l. 212 (#33) ; table rectangulaire, le livre donne la triangulaire |
| `eval_rational_value_simple(u, k, poles, p, d=0, use_span_reduction=true)` : point ou dérivée d'une courbe rationnelle, récursif par ordre | `basisfunctions.ixx:439,1081` | NURBS Book A4.1 pour d = 0 (`NURBS_AUDIT.md`) | — direct | — | `gbs.eval(u, knots_flat, poles, weights, degree, derivative=0, use_span_reduction=True)` en 1D, 2D, 3D, via `add_weights_coord` (`gbsbind.cpp:209-233`) | docstring Python fausse (« Non rational ») |
| `eval_value_deboor_cox(u, k, poles, p)` : point d'une courbe, version qui alloue | `basisfunctions.ixx:734` | NURBS Book A2.2 + A3.1 (déduit, non cité dans le code ; le nom dit « de Boor-Cox ») | `tests_basis_functions.eval_value_deboor_cox`, `basis_funcs_perf` | — | — | 3D seulement de fait, voir Limites |
| `eval_value_par(...)` : variante avec algorithmes parallèles par évaluation | `basisfunctions.ixx:663` | — | — | — | — | aucun appelant ; commentaire « The benifit of paralelization is not obvious » |
| `eval_value_decasteljau(u, k, std::vector<T> poles, p, ...) -> T` : variante scalaire | `basisfunctions.ixx:645` | — | — | — | — | code mort (« TODO Seems dead code », l. 630), ne compile pas si instancié |
| `merge_weights(poles, weights)`, `add_weight(pole, w)`, `add_weights_coord(poles)` (poids 1), `add_weights_coord(poles, weights)` : passage en coordonnées homogènes `(w x, w y, w z, w)` | `basisfunctions.ixx:843,945,966,993` | — | indirect (courbes rationnelles) | — | — (utilisé en interne par `gbs.eval` rationnel) | `merge_weights` et `add_weights_coord(poles, weights)` font la même chose ; seule la seconde vérifie les tailles |
| `weight_projection(pt)` : divise par la dernière coordonnée, origine si poids nul ; `weight_projected_pole<T,dim,rational>(p)` : idem ou copie selon `rational` | `basisfunctions.ixx:867,883` | — | `tests_basis_functions.weight_projection_zero_weight_is_origin` | — | — | — |
| `separate_weights(poles_and_weights, poles, weights)` : inverse de `merge_weights` | `basisfunctions.ixx:916` | — | — direct | — | — | — |
| `scale_poles(poles, s)`, `scaled_poles` ; `scale_weights(poles, mean=1)`, `scaled_weights` : mise à l'échelle des pôles homogènes pour un poids moyen donné | `basisfunctions.ixx:1024-1067` | — | `tests_basis_functions.scale_weights` | — | — | `scaled_weights` ignore `mean_value`, voir Limites |

### Nœuds, degré, découpe (`gbs/knotsfunctions.ixx`, 1299 l. ; module `knots_functions` ; namespace `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `VectorX<T>`, `MatrixX<T>` : alias Eigen dynamiques | `knotsfunctions.ixx:25-27` | — | — | — | — | l'en-tête tire `Eigen/Dense` |
| `check_degree(n, p, min_degree=1)` : lève `std::domain_error` si p < min ou p >= n | `knotsfunctions.ixx:35` | — | `tests_bsinterp.interpolation_argument_guards` | `test_BSCinterp.py::test_knots_and_hermite_checked` | — (effet : `ValueError`) | News.md l. 28 (#228) |
| `build_simple_mult_flat_knots(u, p)` : nœuds « clampés » d'une interpolation, chaque nœud intérieur moyenne de p paramètres | `knotsfunctions.ixx:51` | NURBS Book Éq. 9.8 (commentaire l. 45) | indirect (interpolation) | notebooks `gordon.ipynb`, `loft.ipynb` | `gbs.build_simple_mult_flat_knots(u, degree)` (`gbsbind.cpp:322`) | refuse p = 0 |
| `build_simple_mult_flat_knots(u1, u2, n, p)` : nœuds uniformes, n pôles, nœud j en `j/(n-p)` | `knotsfunctions.ixx:94` | — | `tests_knotsfunctions.simple_mult_flat_knots_even` | `test_BSCinterp.py::test_knots_and_hermite_checked` | `gbs.build_simple_mult_flat_knots(u1, u2, n_poles, degree)` (`gbsbind.cpp:317`) | News.md l. 57 (résultats changés) |
| `unflat_knots(flat, mult, knots)`, `unflat_knots(flat, knots)`, `unflat_knots(flat) -> vector<pair<T,size_t>>` ; `knots_and_mults(flat) -> pair<knots, mults>` | `knotsfunctions.ixx:123,155,194,179` | — | `tests_knotsfunctions.insert_knot`, `refine`, `reduce_degree_removes_knots` | — | `gbs.unflat_knots(knots_flat)` (liste de paires), `gbs.knots_and_mults(flat_knots)` (`gbsbind.cpp:283,327`) | comparaisons à `knot_eps` non identiques entre variantes, voir Limites |
| `flat_knots(knots, mult)` : nœuds plats ; `std::length_error` si tailles différentes | `knotsfunctions.ixx:232` | — | `tests_knotsfunctions.refine`, `increase_deg_Pieg94` | notebook `loft.ipynb` | `gbs.flat_knots(knots, mults)` (`gbsbind.cpp:289`) | — |
| `multiplicity(knots_flat, knot)` : compte à `knot_eps` près ; `multiplicity(u, k_flat)` : compte par égalité exacte (bornes de dichotomie) | `knotsfunctions.ixx:215,263` | — | `tests_knotsfunctions.remove_knot_algo` (2e forme) | — | — | deux surcharges, ordre d'arguments inversé et règle différente |
| `build_mult_flat_knots(k, p, mult)` et `(u1, u2, n, p, mult)` : multiplicité `mult` à l'intérieur, p+1 aux bouts | `knotsfunctions.ixx:277,288` | — | — direct (utilisé par `bssinterp.h`) | — | — | `std::domain_error` si moins de 2 valeurs |
| `adimension(k)` : divise par `back - front` | `knotsfunctions.ixx:306` | — | — direct | — | — | ne retranche pas `front`, voir Limites |
| `enum class KnotsCalcMode { EQUALLY_SPACED, CHORD_LENGTH, CENTRIPETAL }` | `knotsfunctions.ixx:315` | NURBS Book Éq. 9.5 / 9.6 pour corde et centripète (cité par `NURBS_AUDIT.md` § 10.3) | `tests_batch_build.*` | `test_BSCinterp.py::test_cn` | `gbs.KnotsCalcMode` (`gbsbind.cpp:333`) | — |
| `curve_parametrization(pts, mode, adimensionnal=false)` : paramètres de points de passage | `knotsfunctions.ixx:327` | NURBS Book Éq. 9.5 / 9.6 (`NURBS_AUDIT.md`) | `tests_bscurve.curve_parametrization` | — | `gbs.curve_parametrization(pts, mode, adimensional=False)` en 1D, 2D, 3D (`gbsbind.cpp:338-360`) | faute `adimensionnal` côté C++ |
| `insert_knots(u, p, r, UP, P)` : insère u jusqu'à r fois (borné par p - s), met à jour nœuds et pôles, rend un indice de pôle ; `insert_knot(u, p, k, poles)` = r = 1 | `knotsfunctions.ixx:387,457` | NURBS Book A5.1 (`NURBS_AUDIT.md`, ch. 5 ; non cité dans le code) | `tests_knotsfunctions.insert_knots`, `insert_knot`, `refine` | `test_shaping.py::test_move_curve_point` (via `BSCurve.insertKnot`) | via `BSCurve.insertKnot(u, m=1)`, `BSSurface.insertKnotU/V` | — |
| `remove_knot(u, p, num, U, Pw, tol) -> size_t` : retire u jusqu'à num fois sous tolérance, rend le nombre retiré | `knotsfunctions.ixx:574` | NURBS Book A5.8 RemoveCurveKnot (commentaire l. 576) | `tests_knotsfunctions.remove_knot_algo`, `remove_knot` | via `reduceDegree` | — direct | News.md l. 219 (#59) |
| `remove_knot(u, num, U, P, p) -> void` : même algorithme sans test de tolérance | `knotsfunctions.ixx:477` | NURBS Book A5.8 « modified to not check for tolerance » (commentaire l. 463) | `tests_knotsfunctions.increase_deg_Pieg94` | — | — | retire toujours `num` fois |
| `remove_knot(u, p, U, Pw, tol) -> bool` : un seul retrait, version à listes | `knotsfunctions.ixx:714` | NURBS Book A5.8 (déduit, non cité dans le code) | — | — | — | redondante avec la forme `num` ; test strict `d < tol` (l'autre `<=`) |
| `change_bounds(k1, k2, knots)` : reparamétrage affine, bouts posés exactement sur k1 et k2 | `knotsfunctions.ixx:808` | — | `tests_knotsfunctions.changeBounds`, `change_bounds_ends_exact` | `test_json.py` (via `changeBounds`) | via `BSCurve.changeBounds`, surfaces | News.md l. 50 |
| `increase_bezier_degree(P, p, t)` : élève de t le degré d'un segment de Bézier | `knotsfunctions.ixx:830` | NURBS Book Éq. 5.36 (`NURBS_AUDIT.md`) | `tests_knotsfunctions.increase_bezier_degree`, `reduce_bezier_degree_inverts_elevation` | — | — | binôme en `int`, voir Limites |
| `bezier_segments(k, poles, p)` : découpe en segments de Bézier (pôles + intervalle) | `knotsfunctions.ixx:856` | NURBS Book A5.5 par insertions répétées A5.1 (`NURBS_AUDIT.md`) | `tests_knotsfunctions.bezier_segments` | — | — | la décomposition en une passe A5.6 est `bezier_poles` dans `bscurve.h:253` (autre thème, News.md l. 135) |
| `increase_degree(k, poles, p, t)` : élévation de degré d'une B-spline | `knotsfunctions.ixx:979` | NURBS Book A5.9 par décomposition, élévation, retrait de nœuds (`NURBS_AUDIT.md`) | `tests_knotsfunctions.increase_degree`, `increase_deg_Pieg94` | `test_BSCurve.py::test_methods` (via `increaseDegree`) | via `BSCurve.increaseDegree`, `BSSurface.increaseDegreeU/V` | — |
| `reduce_bezier_degree(P)` : réduit de 1 le degré d'un Bézier (p >= 2) | `knotsfunctions.ixx:1037` | NURBS Book § 5.6, BezDegreeReduce de A5.11, Éq. 5.41 / 5.42 (commentaire l. 1026) | `tests_knotsfunctions.reduce_bezier_degree_inverts_elevation` | — | — | `assert(p >= 2)` seulement |
| `reduce_degree(k, poles, p, tol) -> (succès, borne d'erreur)` ; `reduce_degree_rows(k, rows, p, tol)` pour plusieurs rangées au même vecteur de nœuds | `knotsfunctions.ixx:1170,1083` | NURBS Book A5.11 DegreeReduceCurve (commentaire l. 1165) | `tests_knotsfunctions.reduce_degree_round_trip`, `reduce_degree_tolerance`, `reduce_degree_removes_knots`, `reduce_degree_needs_degree_2` (tous via `BSCurve::reduceDegree`) | `test_BSCurve.py::test_reduce_degree`, `test_BSSurface.py::test_reduce_degree` | via `BSCurve.reduceDegree(tol)`, `BSSurface.reduceDegreeU/V(tol)` | News.md l. 210 (#78) |
| `snap_to_knot(knots_flat, u)` : le nœud le plus proche à `knot_eps` près, sinon u | `knotsfunctions.ixx:1186` | — | `tests_knot_cleanup.cut_made_at_the_knot` | — | — | News.md l. 52 (#213) |
| `trim_begin(p, k, poles, u)`, `trim_end(...)`, `trim(p, k, poles, u1, u2)` : découpe par insertion de nœuds | `knotsfunctions.ixx:1207,1235,1261` | — | `tests_knot_cleanup.cut_made_at_the_knot` ; tests de `BSCurve::trim` (autre thème) | `test_BSSurface.py::test_join_curves` (via `trim`) | via `BSCurve.trim(u1, u2, permanently=True)`, `BSSurface.trimU/V` | News.md l. 52 |
| `basis_band` (struct), `basis_band_extent(n_basis, p, u, k)` ; `fill_basis_row(N, row, u, k, p, d)` ; `fill_basis_band(N, row0, u, k, p, d_max)` ; `build_poles_matrix<T,nc>(k_flat, u, deg, n_poles, N)` : assemblage en bande des matrices de collocation | `knotsfunctions.ixx:906-977` | A2.2 / A2.3 (commentaires l. 916-946) | `tests_bscapprox.*`, `tests_bsinterp.large_point_interpolation_banded` | — | — | outils internes de l'interpolation et de l'approximation |
| `insert_unique_ordered(vec, value, tol=knot_eps)`, `insert_ordered(vec, value)` | `knotsfunctions.ixx:1278,1295` | — | — | — | — | la 1re sans appelant |

### Exécution parallèle (`gbs/execution.h`, 172 l., namespace `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| Macros `GBS_PAR_EXEC`, `GBS_SEQ_EXEC` : `std::execution::par,` / `seq,` si `__cpp_lib_execution`, vides sinon ; `GBS_HAS_EXECUTION_POLICIES` | `execution.h:16-31` | — | — | — | — | `bench/PARALLEL_AUDIT.md` TL;DR 7 |
| `par_exec`, `seq_exec`, `parallel_execution_policy`, `sequenced_execution_policy` | `execution.h:35-45` | — | — | — | — | types vides de remplacement sans la bibliothèque parallèle |
| `transform_threshold(first, last, out, op)` (unaire et binaire) : `std::transform` parallèle seulement si la taille atteint `parallel_min_size` | `execution.h:69,78` | — | `tests_parallel_eval.transform_threshold_unary_matches_serial`, `transform_threshold_binary_matches_serial`, et les 10 cas `*_bit_identical` | — | — | `PARALLEL_AUDIT.md` « #88 » |
| `transform_rethrow(first, last, out, op)` : transform toujours parallèle, piège les exceptions et relance la première (plus petit indice) | `execution.h:96` | — | — dans les tests du thème (appelants : `extrema.h`, `bscanalysis.h`, `bssbuild.h`, gbs-mesh) | — | — | exige des itérateurs que `std::next` atteint ; alloue 2 vecteurs de n |
| `build_batch(inputs, build, min_size=parallel_batch_min_size)` : applique `build` à chaque entrée, en parallèle au-delà du seuil, résultats dans l'ordre, première exception relancée | `execution.h:143` | — | `tests_batch_build.build_batch_matches_serial`, `build_batch_empty_input`, `batch_interpolate_bit_identical`, `batch_interpolate_propagates_exception`, `batch_approx_bit_identical` | — | — | News.md l. 206 (#91) ; `base_utilities.md` § 4.4 |

### Quadrature (`gbs/quadrature.h`, 39 l., namespace `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `integrate_kronrod<T, N=15>(f, a, b, max_depth=15, tol=root_epsilon, error=nullptr, L1=nullptr)` : intégrale de f sur [a, b], règle adaptative de Gauss-Kronrod de Boost ramenée à [-1, 1] | `quadrature.h:30` | Gauss-Kronrod adaptatif (Boost.Math, commentaire l. 15) | `tests_bscanalysis.integrate_kronrod_any_width` | — | — (sert `gbs.length`, `length_adaptive_15/31`) | News.md l. 70 |

### Outils de pôles (`gbs/polestools.h`, 101 l., namespace `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `transpose_poles(poles)` : transpose une grille `vector<vector<point>>` ; variante par blocs `transpose_poles(poles, blockSize)` et `transpose_block(...)` | `polestools.h:15,43,64` | — | — direct (appelants : `bssurf.h`, `bsstools.h`) | — | — | la variante par blocs ne teste pas le cas vide |
| `flatten_poles(poles_curves)` : aplatit une grille en un vecteur | `polestools.h:87` | — | — direct (appelants : `bssurf.h`, `bssbuild.h`) | — | — | n'inclut pas `<algorithm>` ni `<iterator>` lui-même |

### Minimisation (`gbs/minimize.h`, 273 l., namespace `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `MinimizeResult<T,n>` : `x`, `f`, `evaluations`, `converged` | `minimize.h:38` | — | tous les cas `tests_minimize.*` | — | — | — |
| `nelder_mead(f, x0, lo, hi, tol_x, max_evaluations=1000 n, initial_step=0.1)` : minimum local de f dans la boîte [lo, hi], sans dérivées | `minimize.h:236` | Nelder-Mead (en-tête l. 4-5, `nelder_mead.md` § 3) | `tests_minimize.rosenbrock`, `quadratic_5d`, `active_bounds`, `one_variable_not_smooth`, `start_on_upper_bound`, `unbounded_and_held_variables`, `nan_is_rejected`, `nan_at_start`, `nowhere_defined`, `corner_with_kink`, `restarts`, `initial_step`, `max_evaluations`, `float`, `callables`, `invalid_arguments`, `agrees_with_extrema` | — | — (choix assumé : SciPy côté Python, `nelder_mead.md` § 5) | `nelder_mead.md` |
| `minimize_detail::Box` (changement de variables `x(z)`, `unwrap`, `z`), `evaluate`, `run` : internes | `minimize.h:46-211` | — | `tests_minimize.unwrap` (teste `Box` directement) | — | — | `nelder_mead.md` § 3.1 et 3.1 bis |

### Concepts et invariants

- **Types gabarits.** `T` flottant (`float` ou `double`), `dim` dimension d'espace ; un point est un `std::array<T,dim>` (`gbslib.h:27`). Les bindings Python n'exposent que `double` (`gbsbind.cpp:91`).
- **Vecteur de nœuds plat.** Toutes les fonctions d'évaluation prennent des nœuds plats (répétés selon leur multiplicité), de taille `n_pôles + p + 1` (`basisfunctions.ixx:502` : `n_polesU = ku.size() - p - 1`). La forme (nœuds distincts, multiplicités) s'obtient par `knots_and_mults` / `unflat_knots` et se repasse à plat par `flat_knots` (`knotsfunctions.ixx:179,232`).
- **Convention de `find_span`.** `n` est le NOMBRE de pôles, pas le dernier indice comme dans le livre (`basisfunctions.ixx:273-280`). Intervalle semi-ouvert `k[s] <= u < k[s+1]`, résultat toujours dans [p, n-1] ; au dernier nœud, intervalle n-1 ; à un nœud intérieur multiple, intervalle de droite (`tests_basis_functions.eval_span`). Les dérivées à un nœud multiple sont donc les dérivées à droite, sauf au dernier nœud.
- **Hors domaine.** `find_span` ne lève pas : au-dessus du dernier nœud il rend n-1, en dessous du premier il rend p (`tests_basis_functions.eval_span`, `find_span_out_of_domain_below`). Les évaluateurs bruts extrapolent donc le polynôme du premier ou du dernier intervalle. Le contrôle des bornes (`OutOfBoundsEval`) est fait plus haut, dans `bscurve.h` et `bssurf.h`.
- **Fermeture au dernier nœud.** `basis_function` de degré 0 vaut 1 au dernier nœud à `knot_eps` près (`basisfunctions.ixx:42`) ; la convention 0/0 = 0 est tenue par les tests `C1 > knot_eps` (l. 52-61).
- **Ordre de dérivée au-dessus du degré.** Résultat exactement nul (`basisfunctions.ixx:85,352,403,788`).
- **Pôles rationnels.** Coordonnées homogènes : un pôle rationnel de dimension `dim` est un `std::array<T, dim+1>`, les `dim` premières coordonnées multipliées par le poids, le poids en dernière composante (`basisfunctions.ixx:843-856,945-955`, commentaire l. 449). Projection par division par la dernière coordonnée ; poids nul rend l'origine (`basisfunctions.ixx:867-881`, `tests_basis_functions.weight_projection_zero_weight_is_origin`).
- **Rangement des pôles de surface.** Vecteur plat, u en boucle interne : pôle (i, j) à l'indice `i + n_polesU * j` (`basisfunctions.ixx:527,809` ; `tests_basis_functions.eval_surf` l. « Pij avec i inner loop »).
- **Sorties des évaluateurs multi-ordres.** Tampons fournis par l'appelant : `CK[0..n]` pour une courbe, `SKL[ku*(nv+1)+kv]` pour une surface (`basisfunctions.ixx:390-395,486-491`).
- **Tolérance de nœuds.** `knot_eps<T>` = 100 epsilon, absolue et non relative à l'étendue des paramètres (`gbsconstants.h:28`). Conséquence documentée : avec des paramètres de quelques centaines, un ulp dépasse `knot_eps` (News.md l. 50).
- **Capacité sans allocation.** Degré <= 24 (`bspline_stack_max_degree`) : tampons sur la pile, coût O(p²). Au-delà : repli sur la récurrence `basis_function`, correcte mais exponentielle (`gbsconstants.h:50-55`, `basisfunctions.ixx:371-381`).
- **Paramétrisation des points.** `curve_parametrization` : `EQUALLY_SPACED` rend toujours [0, 1] ; `CHORD_LENGTH` et `CENTRIPETAL` rendent des abscisses cumulées à partir de 0, ramenées à [0, 1] seulement si `adimensionnal = true` (`knotsfunctions.ixx:327-361`).
- **`insert_knots`.** N'insère jamais au-delà de la multiplicité p (`r = min(r, p - s)`) ; ne fait rien si le nœud est déjà plein, au début ou à la fin, et rend quand même un indice de pôle où la courbe vaut C(u) (`knotsfunctions.ixx:399-404`, `tests_knotsfunctions.insert_knots`). Multiplicité existante comptée par égalité exacte (l. 394-397).
- **Réduction de degré.** `reduce_degree` rend (succès, borne) ; en cas d'échec les nœuds et les pôles ne sont pas modifiés ; la borne est une majoration rigoureuse de max |C - C_réduite| (distance entre polygones de contrôle après remise au même degré et aux mêmes nœuds) (`knotsfunctions.ixx:1060-1081`, `tests_knotsfunctions.reduce_degree_tolerance`). Suppose des nœuds « clampés ».
- **Découpe.** Une coupe à moins de `knot_eps` d'un nœud est faite au nœud (`snap_to_knot`), une coupe à moins de `knot_eps` d'un bout ne fait rien (`knotsfunctions.ixx:1209,1237`).
- **`make_range`.** Lève `std::length_error` si n < 2 ; bornes exactes en 1D ; valeurs intérieures identiques en 1D, 2D, 3D (`math.ixx:95-108`, `tests_math.make_range_without_drift`). Ordre de la grille 2D : `v` varie le plus vite (`math.ixx:126`).
- **Exceptions levées par ce thème.** `std::domain_error` (`check_degree`, `build_mult_flat_knots`), `std::length_error` (`flat_knots`, `add_weights_coord`, `make_range`), `std::invalid_argument` (`reduce_degree_rows` si p < 2, `nelder_mead`), `std::logic_error` (`reduce_degree_rows`, raffinement impossible, l. 1152). Les évaluateurs bruts ne lèvent rien et ne vérifient pas leurs tailles.
- **Parallélisme.** Mécanisme unique : politiques d'exécution de la STL derrière `GBS_PAR_EXEC` ; TBB lié sous UNIX (`CMakeLists.txt:187-189`) ; sur Apple libc++ les macros sont vides et tout est séquentiel (`execution.h:3-4,63-65`). Aucun `std::thread`, OpenMP ni mutex (`PARALLEL_AUDIT.md` « Existing-parallelism inventory »).
- **Déterminisme.** `transform_threshold` et `build_batch` écrivent chaque résultat dans sa case, sans réduction : résultat identique bit à bit quel que soit le nombre de fils (`execution.h:58-61,123-129` ; `tests_parallel_eval.*`, `tests_batch_build.*` comparent par égalité exacte).
- **Exceptions et parallélisme.** Une exception qui sort d'un algorithme parallèle appelle `std::terminate` ; `build_batch` et `transform_rethrow` la piègent et relancent la première dans l'ordre des indices (`execution.h:86-92,131-137`, `tests_batch_build.batch_interpolate_propagates_exception`). `transform_threshold` ne le fait pas.
- **Sûreté des fils.** Les fonctions du thème sont sans état partagé, sauf les deux seuils `parallel_min_size` et `parallel_batch_min_size`, variables globales `inline` non atomiques (`gbsconstants.h:91,107`) : à régler avant de lancer des calculs concurrents (déduit du code, non documenté).
- **`nelder_mead`.** `n` connu à la compilation (`std::array`), simplexe sur la pile ; `T` déduit des tableaux seuls ; bornes infinies = variable libre, `lo == hi` = variable tenue ; `x0` ramené dans la boîte ; NaN pris comme +inf ; arrêt quand chaque sommet est à moins de `tol_x (1 + |x_i|)` du meilleur ; au plus 5 redémarrages ; `converged` faux si le budget est épuisé ou si f n'est fini nulle part (`minimize.h:213-272`, `nelder_mead.md` § 2 et 3). Coefficients d'origine 1, 2, 1/2, 1/2 (`minimize.h:118`).
- **`integrate_kronrod`.** `tol` est relative à l'intégrale, quelle que soit la largeur de [a, b] ; bornes infinies laissées à Boost (`quadrature.h:15-23`, `tests_bscanalysis.integrate_kronrod_any_width`).
- **Côté BREP (appelants évidents).** `gbs-brep` importe les mêmes quatre modules ou en-têtes (`gbs-brep/blend.h`, `fillet.h`, `mesh.h`, etc. contiennent le garde `GBS_USE_MODULES`) et utilise les opérateurs de `vecop`, `angle`, `det`, `knot_eps` ; `gbs-io/knot_cleanup.h` appelle `snap_to_knot`, `remove_knot`, `insert_knots`.

### Limites connues

- **Modules C++20 non testés en CI**, refusés sur Apple, jugés « No-go » par l'audit (`CMakeLists.txt:193-201`, `.github/workflows/ci.yml:266,283,431`, `bench/COMPILE_AUDIT.md` § 6).
- **Degré > 24** : repli exponentiel, et ce chemin n'est couvert par aucun test du thème (`tests_basisfunctions.cpp` l. 568-571 dit éviter le chemin « pathological-degree »). `basis_funcs(..., T*)`, `ders_basis_funs`, `basis_ders` appelés directement avec p > 24 débordent leurs tampons de pile sans contrôle (`basisfunctions.ixx:143-144,174-177`).
- **Aucune validation dans les évaluateurs bruts** : tailles de nœuds et de pôles, nœuds croissants, u dans le domaine ne sont pas vérifiés (`basisfunctions.ixx:344-385`). Depuis Python, `gbs.eval` et `gbs.basis_function` héritent de cette absence de contrôle (accès hors bornes possible avec des tailles incohérentes ; déduit, non testé).
- **Code mort qui ne compile pas** : la surcharge scalaire `eval_value_decasteljau(..., const std::vector<T> &poles, ...) -> T` appelle `eval_index_span`, dont la définition est commentée (`basisfunctions.ixx:313-322,645-659`, « TODO Seems dead code »). Elle a un paramètre gabarit `dim` inutile.
- **`eval_value_deboor_cox`** : initialise `point<T,dim> pt{0., 0., 0.}` (`basisfunctions.ixx:743`), donc ne compile que pour dim >= 3 ; alloue un vecteur par appel ; testée en 3D seulement.
- **`eval_value_par`** : jamais appelée ni testée ; appelle `make_range(i_min, i_max)` qui lève si p = 0 (`basisfunctions.ixx:663-706`, `math.ixx:172-178`).
- **`use_span_reduction`** : paramètre sans effet dans `eval_value_decasteljau` (« kept for API compatibility », `basisfunctions.ixx:346-349`), mais toujours exposé par `gbs.eval`.
- **`scaled_weights(poles, mean_value)`** ignore `mean_value` : il appelle `scale_weights(new_poles)` avec la valeur par défaut 1 (`basisfunctions.ixx:1062-1067`). Non testé.
- **`merge_weights`** ne vérifie pas que `weights` a la taille de `poles` (`basisfunctions.ixx:843-857`), contrairement à `add_weights_coord` (l. 995).
- **Algorithmes parallèles non seuillés** dans `merge_weights`, `separate_weights`, `add_weights_coord`, `scale_poles` (`GBS_PAR_EXEC` direct, `basisfunctions.ixx:847,922,970,1001,1027`), alors que `PARALLEL_AUDIT.md` mesure un coût fixe de 9 à 15 µs par appel pour une petite plage. Coût non mesuré pour ces fonctions.
- **`factorial` et `binomial_law`** : `factorial` déborde au-delà de 12! en `int` et de 20! en `size_t` (`math.ixx:44-67`). `increase_bezier_degree` appelle `binomial_law<T,int>(p+t, i)` (`knotsfunctions.ixx:839`) : une élévation vers un degré >= 13 passerait par un `factorial(int)` débordé (déduit du code, non testé ; aucun test à ce degré trouvé).
- **`operator/(array, L b)`** calcule `a * (L{1}/b)` (`vecop.ixx:145-148`) : avec un diviseur entier le quotient est nul (déduit du code, non testé).
- **Produit scalaire et `sq_norm`** accumulent dans un `double` (`0.0` en valeur initiale, `vecop.ixx:122,171`) quel que soit `T`.
- **`adim(std::vector<T>&)`** (`vecop.ixx:249-258`) : laisse le dernier élément inchangé et appelle `norm` sur chaque élément ; ne compile que si `T` est un `std::array`. Comportement probablement non voulu ; non testé.
- **`adimension(k)`** divise par l'étendue sans retrancher le premier nœud (`knotsfunctions.ixx:306-313`) : le résultat ne va de 0 à 1 que si `k.front() == 0`, contrairement au commentaire.
- **`newton_solve`** : la variable `d0` de la boucle masque celle de la condition d'arrêt, le critère `tol_f` n'agit donc jamais (`math.ixx:198-213`). Aucun appelant, aucun test.
- **`multiplicity`** : deux surcharges à l'ordre d'arguments inversé, l'une à `knot_eps` près, l'autre par égalité exacte (`knotsfunctions.ixx:215,263`).
- **`unflat_knots`** : les trois variantes ne comparent pas pareil à la limite (`<=`, `>`, `<` contre `knot_eps`, `knotsfunctions.ixx:135,165,202`) ; `std::abs` dans l'une, `fabs` dans les autres.
- **`remove_knot`** : trois surcharges aux signatures proches, `(u, num, U, P, p)`, `(u, p, num, U, Pw, tol)`, `(u, p, U, Pw, tol)` ; un appel `remove_knot(u, entier, U, P, entier)` est ambigu ou mal résolu selon les types (déduit). La forme `bool` n'a ni appelant ni test.
- **`remove_knot` sans tolérance** : retire `num` fois sans vérifier que le nœud est retirable ; si ce n'est pas le cas la courbe change (commentaire l. 463-465).
- **`reduce_bezier_degree`** : précondition p >= 2 tenue par `assert` seulement (`knotsfunctions.ixx:1040`).
- **Boucles en `int`** comparées à des `size_t` dans les constructeurs de nœuds (`knotsfunctions.ixx:67,106` ; « TODO use std algo »).
- **Tests désactivés ou sans assertion** : `tests_knotsfunctions.reparam4` est commenté (`tests_knotsfunctions.cpp:625-695`) ; `reparam1/2/3` et `surf_knot_insert` n'ont pas d'assertion sur le résultat géométrique (seule une taille en `reparam3`) ; `eval_span_perf` et `basis_funcs_perf` sont des chronométrages sans assertion.
- **`make_range` 2D et 3D** : les extrémités ne sont pas forcées à `u2`, `v2` comme en 1D (écart possible d'un ulp) (`base_utilities.md` § 8 point 7).
- **`transform_threshold`** ne piège pas les exceptions : une opération qui lève au-delà du seuil termine le processus (`execution.h:86-89` l'explique pour `transform_rethrow`).
- **`nelder_mead`** : minimum local seulement ; pas d'autres contraintes que des bornes ; pas de liaison Python ; le redémarrage double à peu près le coût ; 2 problèmes sur 200 en dimension 5 épuisent le budget (`nelder_mead.md` § 3.2 et 5, `minimize.h:229-231`).
- **`polestools.h`** : `transpose_poles(poles, blockSize)` lit `poles[0]` sans tester le cas vide (`polestools.h:67`) ; aucun test direct.
- **`pybind_interp.cpp`** redéclare `KnotsCalcMode` (`python/pybind_interp.cpp:18`) mais n'est pas dans `python/CMakeLists.txt` : fichier mort.

### Performances

- **Évaluateur de courbe, valeur (d = 0)** : 60 pôles, N = 2e5, clang-21 `-O3 -march=haswell` (`bench/REPORT.md` « issue #30 », harnais `bench/bench_eval_compare.cpp`, date non indiquée) :

  | degré | récursif (ancien) | A2.3 (actuel) | gain | `eval_value_deboor_cox` |
  |---|---|---|---|---|
  | 2 | 49 ns | 9,5 ns | 5,1x | 88 ns |
  | 3 | 143 ns | 14,8 ns | 9,6x | 99 ns |
  | 5 | 848 ns | 25,4 ns | 33,4x | 121 ns |
  | 7 | 4971 ns | 38,1 ns | 130,6x | 173 ns |

- **Dérivées en une passe** (`bench/REPORT.md` « one-pass derivatives ») : `d_dm2` de courbe, degré 3, 95 ns vers 59 ns ; surface (3,3) 30x30, `d_dmu2` environ 150 ns vers 110 ns.
- **News.md v0.5.0 (l. 200-206)** : évaluateur sans allocation O(p²) (#30), dérivées de courbe environ 12 fois plus rapides, évaluation par appel environ 4 fois plus rapide qu'OCCT, évaluateurs en lot 12 à 30 fois plus rapides que la boucle scalaire d'OCCT (#88). Détail dans `bench/COMPARE_AUDIT.md` (autre thème).
- **Parallélisme des évaluations en lot** (`bench/PARALLEL_AUDIT.md`, gcc-15 `-O3`, libstdc++ + TBB, machine à 64 fils, `double`, dim 3) : valeur de courbe (degré 3, 60 pôles) 2,0x à N = 1 000, 7,4x à 10 000 et 100 000, 9,6x à 1 000 000 ; valeur de surface (3,3) 40x40 : 2,4x à 10,1x ; point décalé de surface : 6,7x à 20,9x. Mise à l'échelle du noyau décalé, N = 1e6 : 1,97x à 2 fils, 3,90x à 4, 7,36x à 8, 24x à 64.
- **Seuil** (`PARALLEL_AUDIT.md` « Threshold ») : coût fixe de TBB 9 à 15 µs ; sans seuil, `par` est 25 fois plus lent à N = 10 pour la valeur de courbe ; équilibre vers N = 1000 pour le noyau le plus léger, 50 à 100 pour le plus lourd. D'où `parallel_min_size = 1000`. Appel réel `crv.values()` (« #88 post-implementation ») : 0,86x sous le seuil (surcoût de l'évaluateur générique, pas du parallélisme), 1,06x à 1000, 3,25x à 10 000.
- **Lots de constructions** (`PARALLEL_AUDIT.md` « #91 ») : interpolation (80 points, degré 3) 0,91x à K = 2, 3,08x à 8, 11,4x à 128 ; approximation (400 points, 50 pôles) 1,65x à 2, 4,26x à 8, 18,7x à 128 ; 34 à 35x à K = 1000. D'où `parallel_batch_min_size = 8`.
- **SIMD** (`PARALLEL_AUDIT.md` « SIMD ») : `-march=native -mfma` ne change rien aux noyaux d'évaluation (3,69 ms contre 3,67 ms à N = 100k).
- **Temps de compilation** (`bench/COMPILE_AUDIT.md`, 2026-06-17, clang 20.1.8, Linux, 64 cœurs, 4 unités de test) : construction à froid 20,3 s (en-têtes), 27,3 s (modules), 19,5 s (PCH, -15 % de CPU) ; recompilation de `tests_bscapprox` 20,1 s, 19,4 s (modules), 16,6 s (PCH). Les en-têtes gbs de base ne pèsent qu'environ 10 % du temps d'analyse des en-têtes ; Eigen 34 %, STL 27 %.
- **`integrate_kronrod`** (News.md l. 70) : sur un intervalle de 1e-8, 31 évaluations au lieu de 2 031 585 (57 ms) ; 983 025 évaluations d'une constante avec l'appel direct de Boost.
- **`nelder_mead`** (`nelder_mead.md` § 3.2 et 3.3) : évaluations moyennes sans / avec redémarrage 113 / 226 (n = 2), 251 / 544 (n = 3), 522 / 1 110 (n = 4), 1 032 / 2 288 (n = 5) ; quadratique couplée n = 12 : 6 550 évaluations.
- **`make_range`** (`base_utilities.md` § 5) : pas un chiffre de vitesse mais d'exactitude : écart avec l'ancienne somme 1 ulp (n = 11), 18 ulp (n = 100), 241 ulp soit 2,7e-14 (n = 1000).

### Exemples et illustrations existants

- `tests_basis_functions.eval_basis` : fonctions de base comparées à leurs polynômes fermés (`1-u`, `u`, `(1-u)²`, `2u(1-u)`, `u²`) ; bon exemple d'introduction.
- `tests_basis_functions.basis_funcs` : calcule toutes les fonctions de base d'un vecteur de nœuds non uniforme `{0,0,0,0,1,5,6,8,8,8,8}` sur 1000 points et les trace avec `gbs::plot_basis_funcs` (`gbs-render/vtkfunctionrender.h:18`) si `TEST_PLOT_ON`. Source directe d'une figure.
- `tests_basis_functions.eval_span` : la convention semi-ouverte de `find_span`, y compris nœud double et dernier nœud.
- `tests_basis_functions.eval_degree_0_and_1` : degré 0 (constant par morceaux) et degré 1 (ligne polygonale).
- `tests_knotsfunctions.insert_knots` : insertion, hausse de multiplicité, cas sans effet, avec vérification que la courbe ne bouge pas.
- `tests_knotsfunctions.remove_knot_algo` : aller-retour insertion puis retrait.
- `tests_knotsfunctions.bezier_segments`, `increase_bezier_degree`, `increase_degree` : décomposition et élévation ; `reduce_degree_round_trip`, `reduce_degree_tolerance` : réduction avec borne d'erreur.
- `tests_knotsfunctions.insert_knot` et `increase_deg_Pieg94` : tracés VTK possibles sous `TEST_PLOT_ON` (`gbs::plot`, `crv_dsp`).
- `tests_math.make_range_without_drift` : le cas 0,3 pour n = 11.
- `tests_minimize.rosenbrock`, `corner_with_kink`, `initial_step`, `agrees_with_extrema` : quatre exemples courts et parlants de `nelder_mead`.
- `tests_batch_build.batch_interpolate_bit_identical` : usage de l'interpolation en lot et du seuil.
- Notebooks : `docs/sources/theory/loft.ipynb` (utilise `gbs.flat_knots`, `gbs.build_simple_mult_flat_knots`, `gbs.basis_function` pour bâtir la matrice de collocation), `docs/sources/theory/gordon.ipynb` (`gbs.build_simple_mult_flat_knots`).
- Images de `img/` citées par `ReadMe.md` : aucune ne porte sur ce thème (approximation de profil, interpolation de surface, intersection, loft, offset, courbes sur surface). `img/NURBS_circle_arc.gif` existe mais n'est pas référencée par `ReadMe.md` (l. 6-26).
- `gbs-render/examples` (`vtk_render.cpp`, `vtk_interaction.cpp`) : non lus, pas d'exemple propre à ce thème repéré.

### Points d'attention pour la doc

- **Nom `eval_value_decasteljau`** : l'algorithme n'est ni de Casteljau ni de Boor au sens strict ; c'est la somme des p+1 fonctions de base non nulles (A2.2 / A2.3 puis A3.1), ce que disent les commentaires internes et `NURBS_AUDIT.md`. La doc Doxygen de la fonction dit encore « using simple recursive basis functions » (`basisfunctions.ixx:331,762`), ce qui est faux depuis #30. À dire clairement, sans renommer.
- **`gbs.eval` en Python** regroupe 9 surcharges (courbe, courbe rationnelle, surface ; 1D, 2D, 3D). La docstring des trois surcharges rationnelles dit « Non rational BSplineCurve evaluation » (`gbsbind.cpp:215,224,233`). Pas de surcharge pour les surfaces rationnelles. Aucun test pytest ne couvre `gbs.eval`, `gbs.basis_function`, `gbs.unflat_knots`, `gbs.flat_knots`, `gbs.knots_and_mults`, `gbs.curve_parametrization`, ni les opérateurs `gbs.add/sub/mult/cross/dot/angle/neg/adim/norm` (seuls `gbs.dist`, `gbs.build_simple_mult_flat_knots` et `gbs.KnotsCalcMode` apparaissent dans `python/tests`).
- **Écarts de noms C++ / Python** : `distance` devient `gbs.dist` ; opérateurs devenus fonctions `add`, `sub`, `mult`, `neg`, `dot`, `cross` ; `gbs.adim` rend une copie alors que `gbs::adim` modifie en place ; `gbs.find_span_range` n'est pas `gbs::find_span_range(n, p, u, k)` mais la fonction de `bscshaping.h` (courbe + contraintes) ; `gbs.length` n'est pas `gbs::length(pts)` de `vecop`. Argument `adimensional` en Python, `adimensionnal` en C++.
- **Non exposés en Python** : `find_span`, `basis_funcs`, `ders_basis_funs`, `make_range`, `insert_knots`, `remove_knot`, `increase_degree`, `reduce_degree`, `bezier_segments`, `trim` (accessibles seulement par les méthodes des classes), `nelder_mead`, `integrate_kronrod`, `transform_threshold`, `build_batch`, les seuils `parallel_min_size` / `parallel_batch_min_size` (non réglables depuis Python), `knot_eps`.
- **Numéros de ligne périmés** dans `bench/NURBS_AUDIT.md` (par ex. `find_span` donné en `basisfunctions.ixx:278`, il est en 268 ; `insert_knots` en `knotsfunctions.ixx:366`, il est en 387) et dans `bench/REPORT.md`. `PARALLEL_AUDIT.md` cite encore `gbslib.ixx`, fichier qui n'existe plus. Ne pas recopier ces renvois.
- **`COMPILE_AUDIT.md`** écrit `GBS_USE_PCCH=ON` (faute) dans le tableau 3.1 ; l'option est `GBS_USE_PCH`. Il dit aussi que les `.ixx` marchent « with any C++17/20 compiler », alors que le projet exige C++23.
- **`ReadMe.md`** ne mentionne ni `GBS_USE_MODULES` ni `GBS_USE_PCH`, et ne montre pas comment inclure ou lier la bibliothèque (`find_package(GBS)`, cible `GBS::gbs`) ; à écrire. L'extension `.ixx` laisse croire à des modules obligatoires : dire que ce sont des en-têtes ordinaires.
- **Fautes dans des noms publics** : `adimensionnal` (`curve_parametrization`), `tests_vecop.lentgh`, paramètre `knots_flats` (pluriel) ; `ders_basis_funs` contre `basis_funcs` (funs / funcs).
- **API dupliquées** : `adim` / `normalize` ; `merge_weights` / `add_weights_coord(poles, weights)` ; `unflat_knots` (3 formes) / `knots_and_mults` ; deux `multiplicity` ; trois `remove_knot` ; `cross` / `operator^` ; `eval_value_deboor_cox` / `eval_value_decasteljau` ; `bezier_segments` (insertions répétées) / `bezier_poles` de `bscurve.h` (A5.6).
- **Opérateurs sur `std::array` dans `namespace gbs`** : hors de `gbs`, ils ne sont pas trouvés par recherche dépendante des arguments (les `std::array` vivent dans `std`). Les tests écrivent `using gbs::operator-;` (`tests_basisfunctions.cpp:13`). À expliquer dans la doc d'usage.
- **`operator^`** pour le produit vectoriel : priorité plus basse que `+`, `*` et `==` en C++ ; à signaler (parenthèses obligatoires).
- **Docstrings Doxygen vides ou trompeuses** : `build_simple_mult_flat_knots(u1,u2,n,p)` (« Knot send value »), `adimension` (« ranging from 0. to 1. »), `remove_knot` (« p The order », alors que p est le degré), `eval_value_decasteljau` de surface (« on curve »).
- **Manque de tests directs** : `separate_weights`, `scale_poles`, `scaled_*`, `merge_weights`, `find_span_range`, `multiplicity(knots_flat, knot)`, `build_mult_flat_knots`, `adimension`, `trim_begin` / `trim_end` au niveau bas, `insert_unique_ordered`, `transform_rethrow`, `polestools.h`, `delta(v1, v2)`, `blend`, `cross` 2D, `angle` 2D, `sgn`, `kronecker`, `det`, `newton_solve`, chemin degré > 24, `float` pour les fonctions de base (les tests sont en `double`).
- **Statut des notes** : `base_utilities.md` et `nelder_mead.md` portent « Statut : À valider ». La signature donnée dans `nelder_mead.md` § 2 (`const F &f`, `T tol_x`) diffère du code (`F &&f`, `std::type_identity_t<T>`), que le texte de la même section décrit pourtant.
- **Figures qui manquent et seraient utiles** : (1) les fonctions de base N_{i,p} d'un vecteur de nœuds avec un nœud multiple, rendu réel par `plot_basis_funcs` du test `basis_funcs` ; (2) polygone de contrôle avant et après insertion d'un nœud (test `insert_knot`, tracé existant) ; (3) décomposition en segments de Bézier puis élévation de degré (test `increase_deg_Pieg94`) ; (4) schéma de la convention semi-ouverte de `find_span` à un nœud double ; (5) courbe du gain parallèle en fonction de N avec le seuil 1000 (données de `PARALLEL_AUDIT.md` [6a]/[8]) ; (6) trajectoire du simplexe de Nelder-Mead sur Rosenbrock ou sur le cas `corner_with_kink` ; (7) trois paramétrisations (uniforme, corde, centripète) des mêmes points.
- **Rencontré et ignoré** : `gbs-cuda/basisfunctions.cuh` (fonctions de base en `float` avec Thrust, option `GBS_USE_CUDA=OFF` par défaut), cité par `PARALLEL_AUDIT.md` ; non lu, hors des en-têtes de la mission.

## Thème B : Classes de courbes et de surfaces, géométrie élémentaire exacte, transformations

Périmètre : la hiérarchie `Geom` / `Curve` / `Surface`, les B-splines (rationnelles ou non) et leurs méthodes d'édition, les courbes dérivées (droite, cercle, restreinte, composite, prolongée, inversée, reparamétrée, décalée, sur surface), la surface de révolution, les surfaces décalées, les NURBS exactes des coniques et des surfaces élémentaires, les primitives analytiques, et les transformations de points, de courbes et de surfaces. Les algorithmes d'évaluation et de nœuds appelés par ces classes (`basisfunctions.ixx`, `knotsfunctions.ixx`) relèvent d'un autre thème : ils ne sont cités ici que comme référence.

Convention des colonnes « Tests » : les tests C++ sont écrits `TEST(suite, nom)` (en-tête `doctest_gtest.hpp`) ; le « nom du cas » est le second argument.

### Hiérarchie de classes (vue d'ensemble)

```
Geom<T,dim>                                   bscurve.h:28   (T flottant, static_assert)
├─ Curve<T,dim>                               bscurve.h:36   (abstraite : value, bounds)
│  ├─ BSCurveGeneral<T,dim,rational>          bscurve.h:339  (pôles, nœuds plats, degré, bornes)
│  │  ├─ BSCurve<T,dim>                       bscurve.h:688
│  │  └─ BSCurveRational<T,dim>               bscurve.h:723
│  ├─ Line<T,dim>                             curveline.h:7
│  ├─ Circle<T,dim> → Circle2d<T>, Circle3d<T>  curvecircle.h:8, 59, 80
│  ├─ CurveTrimmed, CurveComposite, CurveExtended, CurveReversed, CurveReparametrized
│  ├─ CurveOffset<T,dim,Func> → CurveOffset2D<T,Func>, CurveOffset3D<T,Func>   curveoffset.h:115, 158, 204
│  ├─ CurveOnSurface<T,dim>                   curveonsurface.h:9
│  └─ ElementaryCurve<T> (3D) → LineCurve<T>, EllipseCurve<T>   primitives.h:128, 154, 194
└─ Surface<T,dim>                             bssurf.h:89    (abstraite : value, bounds)
   ├─ BSSurfaceGeneral<T,dim,rational>        bssurf.h:409
   │  ├─ BSSurface<T,dim>                     bssurf.h:1097
   │  └─ BSSurfaceRational<T,dim>             bssurf.h:1114
   ├─ SurfaceOfRevolution<T> (3D)             surfaceofrevolution.h:17
   ├─ OffsetSurface<T> (3D)                   offsets.h:221
   └─ ElementarySurface<T> (3D) → Plane, CylindricalSurface, ConicalSurface, SphericalSurface, ToroidalSurface   primitives.h:251, 314, 360, 407, 466, 525
Hors hiérarchie : BSCfunction<T> (bscurve.h:774, enveloppe d'une BSCurve<T,1>), BSSfunction<T> (bssurf.h:1173, enveloppe d'une BSSurface<T,1>), Frame3<T> (primitives.h:75).
```

Alias de types :

| Alias | Source | Remarque |
|---|---|---|
| `BSCurve2d_f` | `bscurve.h:827-831` | **Défaut** : la ligne orpheline `template <typename T, size_t dim>` (l. 827) précède ce `using` ; `BSCurve2d_f` devient donc un alias gabarit et `gbs::BSCurve2d_f` seul n'est pas un type (déduit de la lecture ; aucun usage dans le dépôt). |
| `BSCurve3d_f`, `BSCurve2d_d`, `BSCurve3d_d` | `bscurve.h:832-834` | `BSCurve<float,3>`, `BSCurve<double,2>`, `BSCurve<double,3>`. `BSCurve2d_d` est utilisé par `tests_bscurve.cpp` « reverse_keeps_exact_ends ». |
| `BSCurveRational2d_f`, `3d_f`, `2d_d`, `3d_d` | `bscurve.h:835-838` | |
| `BSSurface2d_f`, `3d_f`, `2d_d`, `3d_d`, `BSSurfaceRational2d_f`, `3d_f`, `2d_d`, `3d_d` | `bssurf.h:1202-1209` | |
| `BSCurveInfo<T,dim>` | `bscurve.h:328` | `tuple<pôles, nœuds plats, degré>` |
| `BSSurfaceInfo<T,dim>` | `bssurf.h:392` | `tuple<pôles par rangée, nœuds U, nœuds V, degU, degV>` |
| `Matrix3<T>`, `Vector3<T>`, `Matrix4<T>`, `Vector4<T>` | `transformpoints.h:8-15` | alias Eigen |
| `point`, `ax1`, `ax2`, `points_vector` | `gbs/gbslib.h:28-34` | `ax1 = {origine, direction}`, `ax2 = {origine, axe, direction de référence}` (hors thème, rappelés car partout utilisés) |

Côté Python (module `pygbs.gbs`), tout est en `double` ; le suffixe est la dimension : `Curve1d/2d/3d`, `BSCurve1d/2d/3d`, `BSCurveRational1d/2d/3d`, `Surface1d/2d/3d`, `BSSurface1d/2d/3d`, `BSSurfaceRational1d/2d/3d` (`python/gbsBindCurves.cpp:7-9`, `gbsBindSurfaces.cpp:7-9`). Aucune classe `float`.

### Courbes : base et B-splines (`gbs/bscurve.h`, 838 l., namespace `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `Geom<T,dim>` : racine de la hiérarchie, impose `T` flottant | `bscurve.h:28` | — | — | — | `gbs.Geom1d/2d/3d` (`gbsbind.cpp:134-136`) ; `SurfaceNd` n'en hérite pas côté Python (`gbsBindSurfaces.h:141`) | — |
| `Curve::value(u, d=0)` : point ou dérivée d'ordre d (virtuelle pure) | `bscurve.h:46` | — | toutes les suites | toutes | `CurveNd.value(u, d=0)`, `__call__` | — |
| `Curve::values(u_lst, d=0)` : évaluation en lot, parallèle au-delà de `parallel_min_size` | `bscurve.h:66` | — | `tests_bscurve.cpp` « curve_values » | `test_BSCurve.py::test_methods` | surcharge liste de `value` et `__call__`, rend un tableau numpy (N, dim) (`gbsBindCurves.h:108-116, 169-177`) ; pas de nom `values` | News l. 201-202 |
| `Curve::bounds()` : {u1, u2} (virtuelle pure) | `bscurve.h:81` | — | partout | partout | `bounds()` | — |
| `Curve::has_second_derivatives()` : faux si `value` ne donne pas la dérivée seconde | `bscurve.h:87` | — | `tests_offsets.cpp` « exact_derivatives_against_the_primitives » (côté surface) ; `tests_bscanalysis`, `tests_extrema` (autres thèmes) | — | — | `nlopt_removal.md` (cité par `docs/index.rst`) |
| `Curve::midPosition()` : milieu des bornes | `bscurve.h:88` | — | — | — | `midPosition()` | — |
| `Curve::operator()(u, d)`, `begin(d)`, `end(d)` | `bscurve.h:96, 103, 113` | — | `tests_bselementary.cpp` « circle_arcs » | `test_elementary.py::test_arcs` (`end`) | `__call__`, `begin(d=0)`, `end(d=0)` | — |
| `Curve::derivatives(u, n, CK)` : dérivées 0..n en un appel ; par défaut boucle sur `value` | `bscurve.h:126` | — | `tests_curve_derivatives.cpp` « derivatives_match_per_order_value_nonrational », « ..._rational » | — | — | News l. 200 |
| `Curve::d_dm(u)`, `d_dm2(u)` : dérivées première et seconde par rapport à l'abscisse curviligne | `bscurve.h:136, 147` | — | `tests_curve_derivatives.cpp` « d_dm_is_unit_tangent_on_parabola », « d_dm2_matches_closed_form_on_parabola » | — | `d_dm(m)`, `d_dm2(m)` | News l. 214-215 |
| `Curve::d_dms(u_lst)`, `d_dm2s(u_lst)` : les mêmes en lot | `bscurve.h:166, 185` | — | `tests_bscurve.cpp` « d_dm_vectorized » | — | surcharges liste de `d_dm`, `d_dm2` (numpy) ; noms `d_dms`/`d_dm2s` absents | News l. 214-215 |
| `OutOfBoundsCurveEval<T>` : exception d'évaluation hors bornes (dérive de `OutOfBoundsEval`, donc de `std::domain_error`) | `bscurve.h:198`, `exceptions.h:8` | — | `tests_bscurve.cpp` « eval_except », « eval_out_of_bounds_throws » | — | `ValueError` (conversion pybind11 de `std::domain_error`, déduit) | — |
| `check_curve(np, knots, p)` : nœuds croissants, `p+1+np == #nœuds`, `np >= p+1` ; écrit sur `std::cerr` | `bscurve.h:208` | — | « ctor_rejects_too_few_poles », « ctor_rejects_unordered_and_wrong_size_knots » | — | — | — |
| `bezier_poles(U, Pw, p)` : pôles de la décomposition de Bézier d'une B-spline à nœuds serrés aux extrémités ; `nullopt` sinon ou si multiplicité intérieure > p | `bscurve.h:253` | NURBS Book A5.6 (commentaire l. 243 ; News l. 135) | « bezier_poles » (1e-12, degrés 1 à 5, rationnel compris) | — | — | — |
| `BSCurveGeneral` constructeurs : (pôles, nœuds, multiplicités, p) ; (pôles, poids, nœuds, multiplicités, p) ; (pôles, nœuds plats, p) | `bscurve.h:356, 375, 393` | — | « curve_values », « HardPoints » (`tests_curves.cpp`) | `test_BSCurve.py::test_ctor` | `BSCurveNd(poles, knots_flats, degree)`, `(poles, knots, mults, degree)`, copie (`gbsBindCurves.h:35-43`) | — |
| `isRational()`, `degree()`, `order()` | `bscurve.h:402, 411, 420` | — | `degree` partout ; `isRational`, `order` : aucun | `test_methods` (`degree`) | `degree()` seulement | `isRational` n'est pas `const` |
| `knotsFlats()`, `knots()`, `mults()` | `bscurve.h:429, 438, 447` | — | « bezier_poles », « reverse_keeps_exact_ends » | `test_reduce_degree` | idem | `knots()`/`mults()` recalculent à chaque appel |
| `info()` : tuple (pôles, nœuds plats, degré) | `bscurve.h:470` | — | — (celle des surfaces : `tests_bssurftools.cpp`) | — | — | — |
| `insertKnot(u, m=1)` : insère m fois le nœud u | `bscurve.h:482` | NURBS Book A5.1 (`bench/NURBS_AUDIT.md` l. 104, via `insert_knots`) | « bezier_poles » ; `tests_knotsfunctions.cpp`, `tests_bsctools.cpp` | `test_shaping.py`, `test_step.py` | `insertKnot(u, m=1)` | — |
| `insertKnots(km)` : amène chaque nœud à la multiplicité demandée | `bscurve.h:491` | répétition de A5.1 (déduit) | aucun | — | — | prend une référence non constante ; « TODO: improve efficiency » l. 494 |
| `removeKnot(u, tol, m=1)` : retire le nœud si l'écart reste sous tol | `bscurve.h:507` | NURBS Book A5.8 (`NURBS_AUDIT.md` l. 111, via `remove_knot`) | aucun appel de la méthode (la fonction libre est testée dans `tests_knotsfunctions.cpp`) | — | `removeKnot(u, tol, m=1)` | — |
| `poles()`, `poles_begin()`, `poles_end()`, `pole(id)` (lecture et écriture, `std::out_of_range`) | `bscurve.h:516-576` | — | « pole_and_buffer_guards » | `test_reduce_degree` (`poles`) | `poles()`, `pole(i)` | en Python, `pole(i)` rend une copie (déduit) |
| `copyPoles(poles)`, `movePoles(poles)` : remplace les pôles, `std::length_error` si la taille diffère | `bscurve.h:527, 540` | — | « pole_and_buffer_guards » | — | `copyPoles` seulement | — |
| `copyKnots(flatKnots)` : remplace les nœuds (même nombre), met les bornes à jour | `bscurve.h:582` | — | « pole_and_buffer_guards » | — | `copyKnots` | pas de `check_curve` après remplacement |
| `reverse()`, `reversed()` : inverse le sens ; les bornes et les nœuds extrêmes restent exacts | `bscurve.h:595, 614` | — | « reverse_keeps_exact_ends » | `test_json.py` | `reverse()`, `reversed()` | commentaire l. 600-603 |
| `trim(u1, u2, permanently=true)` : restreint à [u1, u2] ; si `permanently` est faux, seules les bornes changent | `bscurve.h:628` | insertion de nœuds (`gbs::trim`, autre thème) | « reverse_keeps_exact_ends », `tests_curves.cpp` « composite », « smooth_spans » | `test_BSSurface.py` | `trim(u1, u2, permanently=True)` | News l. 52 |
| `changeBounds(k1, k2)`, `changeBounds({k1, k2})` : reparamétrage affine des nœuds | `bscurve.h:642, 652` | — | « pole_and_buffer_guards », « smooth_spans » | `test_json.py` | deux surcharges | News l. 50 |
| `increaseDegree(step=1)` | `bscurve.h:664` | NURBS Book A5.9, par décomposition de Bézier, éq. 5.36 et retrait des nœuds (`NURBS_AUDIT.md` l. 113) | « curve_increase_degree » (float, 1e-6) | `test_methods` | `increaseDegree(step=1)` | — |
| `reduceDegree(tol)` : réduit le degré de 1 si possible, rend (succès, borne d'erreur) ; non rationnel seulement (`requires`) | `bscurve.h:677` | NURBS Book A5.11 (commentaire l. 672 ; News l. 210) | `tests_knotsfunctions.cpp` | `test_BSCurve.py::test_reduce_degree` | `reduceDegree(tol)` sur `BSCurveNd` seulement | — |
| `BSCurve::value`, `derivatives` : évaluation non rationnelle, lève hors de bornes ± `knot_eps` | `bscurve.h:693, 702` | NURBS Book A3.1, A3.2 (`NURBS_AUDIT.md` l. 71-72) | « eval_matches_recursive_basis_ground_truth », « deriv_span_reduction_matches_full_span » | `test_methods` | `value`, `__call__` | — |
| `poles_projected(poles)` : pôles homogènes vers cartésiens | `bscurve.h:714` | — | indirect | — | — | — |
| `BSCurveRational` constructeurs : (pôles dim, nœuds plats, p) poids 1 ; (pôles dim, nœuds plats, poids, p) ; (pôles dim, nœuds, mults, poids, p) ; depuis `BSCurve` ; hérités (pôles homogènes) | `bscurve.h:727-741` | — | `tests_bscurve.cpp` « eval_out_of_bounds_throws » ; `gbs-occt/tests/tests_curvesbuild.cpp` | `test_BSCurve.py::test_ctor`, `test_BSCurveTools.py` | `BSCurveRationalNd(poles, knots_flats, weights, degree)`, `(poles, knots, mults, weights, degree)` et les deux formes homogènes (`gbsBindCurves.h:241-255`) | pas de liaison Python de la conversion depuis `BSCurve` |
| `BSCurveRational::value`, `derivatives` | `bscurve.h:742, 750` | NURBS Book A4.1, A4.2 (`NURBS_AUDIT.md` l. 82-83) | « derivatives_match_per_order_value_rational » | — | `value` | — |
| `polesProjected()`, `weights()` | `bscurve.h:758, 763` | — | `tests_oi.cpp`, `tests_tojson.cpp`, `tests_bsctools.cpp` | — | `polesProjected()`, `weights()` | — |
| `BSCfunction<T>` : fonction scalaire B-spline ; `value(u,d)`, `operator()`, `bounds`, `changeBounds` (2 formes), `begin`, `end`, `basisCurve`, `poles_array` (statique) | `bscurve.h:774-825` | — | `tests_bscurve.cpp` « curve_reparametrized » ; `tests_curves.cpp` « curve3d_rational_offset » ; `tests_tojson.cpp` | `test_BSCFunction.py::test_interp` | `gbs.BSCfunction` : 5 constructeurs, `value`, `__call__`, `basisCurve`, `bounds`, `changeBounds`, pickle, `__repr__` (`gbsBindCurves.cpp:96-140`) ; `begin`/`end` absents | — |

### Surfaces : base et B-splines (`gbs/bssurf.h`, 1210 l., namespace `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `inverted_uv_poles(poles, n_new_poles_u)`, `invert_uv_poles` : transposition du tableau de pôles | `bssurf.h:27, 49` | — | indirect (« invertUV ») | — | — | TODO l. 16 : à déplacer |
| `OutOfBoundsSurfaceUEval`, `...VEval`, `...IsoU`, `...IsoV` | `bssurf.h:55-80` | — | `tests_bssurf.cpp` « eval_except », « eval_out_of_bounds_throws » | — | `ValueError` (déduit) | — |
| `Surface::value(u, v, du=0, dv=0)` (virtuelle pure) et `value({u,v}, du, dv)` | `bssurf.h:101, 111` | — | partout | `test_BSSurface.py::test_ctor` | `value(u, v, du=0, dv=0)`, `value(uv, ...)`, `__call__` | — |
| `Surface::values(uv_lst, du, dv)` et `values(u_lst, v_lst, du, dv)` : en lot, par paires (pas une grille) | `bssurf.h:136, 166` | — | `tests_surface_derivatives.cpp` « vectorized_arc_length_derivatives_match_scalar » (dérivées), `bench/bench_compare_occt.cpp` | `test_ctor` (`srf(u_arr, v_arr)`) | surcharges liste de `value` et `__call__` (numpy) | la 2e forme vérifie les tailles par `assert` seulement |
| `Surface::bounds()` : {u1, u2, v1, v2} ; `boundsU()`, `boundsV()` | `bssurf.h:184, 197, 204` | — | `tests_bselementary.cpp` « revolution » | `test_primitives.py` | `bounds()` seulement | — |
| `Surface::has_second_derivatives()` | `bssurf.h:190` | — | `tests_offsets.cpp` | — | — | — |
| `Surface::tangent(u, v, delta_u, delta_v)` : S_u Δu + S_v Δv | `bssurf.h:237` | — | aucun | — | — | — |
| `Surface::derivatives(u, v, nu, nv, SKL)` : dérivées mixtes, rangement `SKL[ku*(nv+1)+kv]` | `bssurf.h:251` | — | « derivatives_match_per_order_value » | — | — | — |
| `d_dmu`, `d_dmv`, `d_dmu2`, `d_dmv2` : dérivées par rapport à l'abscisse curviligne des isoparamétriques | `bssurf.h:263-309` | — | « d_dmu_is_unit_tangent_along_u », « d_dmv_... », « d_dmu2_matches_closed_form_along_u », « d_dmv2_... », « d_dmu2_on_nurbs_circle_is_curvature_vector » | — | `d_dmu(u, v)` etc. | commentaire trompeur : « u-iso curve » désigne u ↦ S(u, v) à v fixé (l. 259-261) |
| `d_dmus`, `d_dmvs`, `d_dmu2s`, `d_dmv2s` : en lot | `bssurf.h:320-389` | — | « vectorized_arc_length_derivatives_match_scalar » | — | surcharges liste de `d_dmu`... (numpy) | News l. 214-215 |
| `BSSurfaceGeneral` constructeurs : (pôles, nœuds plats U, V, degU, degV) ; (pôles, nœuds U, V, mults U, V, degU, degV) ; depuis `BSSurfaceInfo` | `bssurf.h:427, 449, 456` | — | « ctor », « ctor_rejects_invalid » | `test_ctor` | les deux premiers + copie (`gbsBindSurfaces.h:38-66`) | — |
| `info()` | `bssurf.h:476` | — | `tests_bssurftools.cpp` | — | — | voir Limites (cas rationnel) |
| `degreeU/V()`, `orderU/V()`, `knotsFlatsU/V()`, `knotsU/V()`, `multsU/V()`, `nPolesU/V()` | `bssurf.h:493-589, 757, 767` | — | « ctor », « increaseDegree » | `test_reduce_degree` | tous sauf `orderU/V` | — |
| `insertKnotU(u, mult=1)`, `insertKnotV(v, mult=1)` : rend l'indice d'insertion | `bssurf.h:602, 636` | NURBS Book A5.2, par A5.1 sur chaque rangée (`NURBS_AUDIT.md` l. 105) | « insertKnotU » | `test_BSSurface.py` | `insertKnotU(u, m=1)`, `insertKnotV(v, m=1)` | — |
| `poles()`, `pole(i, j)`, `polesU(j)`, `polesV(i)`, `poles_begin/end()`, `copyPoles`, `movePoles` | `bssurf.h:665-810` | — | « ctor », « extract_row_col » | — | `poles()`, `pole(i, j)` | voir Limites (indices de `pole`) |
| `bounds()`, `derivatives(...)` (redéfinies) | `bssurf.h:817, 822` | rationnel : NURBS Book A4.4 sur une passe A2.3 par direction (commentaire l. 829 ; News l. 212) ; non rationnel : A3.6 (`NURBS_AUDIT.md` l. 76) | « derivatives_match_per_order_value », « rational_all_weights_one_matches_non_rational », « rational_weighted_matches_finite_differences », « deriv_span_reduction_matches_full_span » | — | `bounds()` | — |
| `changeUBounds(k1, k2)`, `changeVBounds(k1, k2)` | `bssurf.h:844, 859` | — | `tests_bssjoin.cpp`, `tests_knotsfunctions.cpp` | — | idem | News l. 50 |
| `increaseDegreeU()`, `increaseDegreeV()` : +1 | `bssurf.h:871, 903` | NURBS Book A5.10, A5.9 par rangée (`NURBS_AUDIT.md` l. 114) | « increaseDegree » | `test_BSSurface.py` | idem | pas de paramètre `step` (la courbe en a un) |
| `reduceDegreeU(tol)`, `reduceDegreeV(tol)` : non rationnel seulement | `bssurf.h:918, 943` | NURBS Book A5.11 par rangée (News l. 210) | « reduceDegree_round_trip », « reduceDegree_tolerance » | `test_BSSurface.py::test_reduce_degree` | idem, sur `BSSurfaceNd` | — |
| `invertUV()` : échange U et V | `bssurf.h:956` | — | « invertUV » | `test_BSSurface.py` | `invertUV()` | — |
| `reverseU()`, `reverseV()` | `bssurf.h:969, 994` | — | « reverseU », « reverseU_keeps_exact_ends » | `test_BSSurface.py::test_reverse` | idem | News l. 224 (ancien défaut de `reverseV` en Python) |
| `trimU(u1, u2)`, `trimV(v1, v2)` : restriction définitive | `bssurf.h:1011, 1046` | insertion de nœuds (`gbs::trim`) | « trimU » (1e-6) | — | idem | pas d'option « bornes seules » |
| `isoU(u)`, `isoV(v)` : isoparamétrique sous forme de B-spline | `bssurf.h:1061, 1082` | insertion du nœud à la multiplicité du degré (code l. 1070) | « isoUV » (1e-15), « isoUV_mult » | `test_BSSurface.py`, `test_json.py` | `isoU(u)`, `isoV(v)` | — |
| `BSSurface::value` | `bssurf.h:1102` | NURBS Book A3.5 (`NURBS_AUDIT.md` l. 75) | « ctor » (valeur du NURBS Book) | `test_ctor` | `value` | — |
| `BSSurfaceRational` constructeurs : hérités (pôles homogènes) ; (pôles dim, poids, nœuds plats U, V, degU, degV) ; (pôles dim, poids, nœuds U, V, mults U, V, degU, degV) | `bssurf.h:1117-1132` | — | « ctor » | — | les quatre formes (`gbsBindSurfaces.h:218-245`) | ordre (pôles, poids, nœuds) : différent de `BSCurveRational` (pôles, nœuds, poids) |
| `BSSurfaceRational::value` : projection de l'évaluation homogène ; dérivées par `derivatives` | `bssurf.h:1133` | NURBS Book A4.3, A4.4 (`NURBS_AUDIT.md` l. 84-85 ; commentaire l. 1146) | « ctor », « rational_weighted_matches_finite_differences » | `test_elementary.py` | `value` | alloue un `std::vector` par dérivée demandée (l. 1147) |
| `polesProjected()`, `weights()` | `bssurf.h:1153, 1162` | — | `tests_bselementary.cpp` (indirect) | — | idem | — |
| `BSSfunction<T>` : fonction scalaire de (u, v) ; `operator()`, `bounds`, `basisSurface` | `bssurf.h:1173-1200` | — | aucun | aucun | `gbs.BSSfunction` (4 constructeurs, `__call__`, `bounds`, `basisSurface`, pickle ; `gbsBindSurfaces.cpp:58-102`) | pas de méthode `value` ; `bounds()` non `const` |

### Courbes dérivées (`gbs/curveline.h` 60 l., `curvecircle.h` 100 l., `curvetrimmed.h` 27 l., `curvecomposite.h` 47 l., `curveextended.h` 170 l., `curveReversed.h` 60 l., `curvereparametrized.h` 61 l., `curveonsurface.h` 86 l., namespace `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `Line<T,dim>` : droite par deux points ou par un `ax1` ; direction normée, le paramètre est la distance à l'origine ; bornes `{lowest(), max()}` ; `getAx()` | `curveline.h:7-59` | — | `tests_curves.cpp` « line », « line_negative_parameter » | `test_BSCurve.py::test_line_negative_parameter` | `gbs.Line1d/2d/3d` (2 constructeurs, copie, pickle, `__repr__`) ; `getAx` absent | News l. 152 |
| `Circle<T,dim>` (dim 2 ou 3) : `bounds()` = [0, 2π], `getAx`, `getR`, `setR`, `getX`, `getZ`, `getC` | `curvecircle.h:8-56` | — | « circle » | aucun | via `Circle2d`, `Circle3d` | `value` n'est pas définie ici (classe abstraite) |
| `Circle2d<T>(r=1, C={0,0})` : `value(u, d)` par rotation du vecteur de départ, la dérivée d'ordre d est une rotation de d·π/2 | `curvecircle.h:59-77` | — | « circle » (1e-6) | aucun | `gbs.Circle2d(r=1., C=[0,0])`, `value`, `__call__`, propriété `r`, `c()`, pickle | voir Limites (`setR`) |
| `Circle3d<T>(r, ax2)` ou `(r=1, ax1)` | `curvecircle.h:80-99` | — | « circle » (tracé seulement pour le 3D) | aucun | `gbs.Circle3d`, `value`, `__call__`, `r()`, `c()`, `z()`, pickle | voir Limites (axe quelconque) |
| `CurveTrimmed<T,dim>(p_crv, u1, u2)` : la même courbe restreinte ; lève hors bornes ; `basisCurve()` | `curvetrimmed.h:8-27` | — | « trimmed » (tracé), « line_negative_parameter », « smooth_spans » | aucun | `gbs.CurveTrimmedNd(crv, u1, u2)` et copie ; ni `basisCurve`, ni `__repr__`, ni pickle | — |
| `CurveComposite<T,dim>(crv_lst)` : courbes bout à bout, le paramètre cumule les longueurs des intervalles depuis la borne basse de la première ; `curves()` | `curvecomposite.h:9-46` | — | « composite » (construction et tracé), « smooth_spans » ; `tests_bscanalysis.cpp`, `tests_intersect_curves.cpp` | aucun | — (seule la valeur d'énumération `entity_type.CurveComposite` existe, `gbsbind.cpp:774`) | voir Limites |
| `CurveExtended<T,dim>(crv, clamped=false)` : hors bornes, valeur figée (`clamped`) ou prolongement linéaire par la tangente ; bornes infinies ; `basisCurve()`, `isClamped()` | `curveextended.h:23-169` | — | aucun | `test_BSCurve.py::test_ext` | `gbs.CurveExtendedNd(crv, clamped=False)`, `basisCurve`, `isClamped`, pickle | — |
| `CurveReversed<T,dim>(crv)` : C(u2 - (u - u1)), signe alterné selon l'ordre de dérivation ; mêmes bornes ; `basisCurve()` | `curveReversed.h:11-59` | — | « smooth_spans » (bornes seulement) | aucun | `gbs.CurveReversedNd(crv)`, `basisCurve`, pickle | valeurs et dérivées non testées |
| `CurveReparametrized<T,dim>(crv, f_u)` : C(f(m)), dérivées 1 et 2 par la règle de la chaîne ; bornes de f ; `basisCurve`, `paramFunction`, `setParamFunction` | `curvereparametrized.h:8-61` | — | `tests_bscurve.cpp` « curve_reparametrized » (float, 1,2e-4) | aucun | `gbs.CurveReparametrizedNd(crv, f_u)` et les trois accesseurs, pickle | d > 2 : `std::runtime_error("Not implemented yet.")` l. 40 |
| `CurveOnSurface<T,dim>(crv2d, srf)` : S(c(u)) ; dérivées 1 et 2 par la règle de la chaîne ; `has_second_derivatives` de la surface ; `basisCurve`, `basisSurface`, `p_basisCurve`, `p_basisSurface` | `curveonsurface.h:9-86` | — | `tests_curves.cpp` « curve_on_surface » (construction, approximation, tracé ; aucune assertion numérique) | `test_CurveOnSurface.py::test_ctor` (d = 0) | `gbs.CurveOnSurface1d/2d/3d(crv, srf)`, copie, `basisCurve`, `basisSurface`, pickle, `__repr__` | voir Limites (dérivée seconde fausse) ; d > 2 : « Not implemented yet. » l. 62 |

### Ruptures et contrôles (`gbs/curvebreaks.h` 100 l., `gbs/curvescheck.h` 49 l., namespace `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `smooth_spans(c, a, b)` et `smooth_spans(c)` : extrémités des intervalles de [a, b] où la courbe est lisse (nœuds d'une B-spline, raccords d'une composite, courbe sous une `CurveTrimmed` ou une `CurveReversed`) | `curvebreaks.h:80, 95` | — | `tests_curves.cpp` « smooth_spans », « smooth_spans_scale » | — | — | News l. 65 |
| `curve_breaks_detail::eps`, `inner_breaks` (internes) : tolérance `knot_eps × max(1, |a|, |b|)` | `curvebreaks.h:24, 31` | — | idem | — | — | — |
| `check_curves_bounds<T,dim>(begin, end)` : toutes les courbes d'un conteneur ont les mêmes bornes à `knot_eps` près | `curvescheck.h:15` | — | `tests_checkcurves.cpp` « curves_bounds » | — | — | — |
| `check_p_curves_bounds<T,dim>(begin, end)` : idem pour un conteneur de pointeurs | `curvescheck.h:37` | — | « curves_bounds » | — | — | — |

### Courbes décalées (`gbs/curveoffset.h`, 236 l., namespace `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `CurveOffset<T,dim,Func>` : base ; `bounds`, `changeBounds`, `basisCurve`, `offset` | `curveoffset.h:115-148` | — | via les classes dérivées | — | `CurveOffsetNd_bs_base`, `CurveOffsetNd_func_base` (classes vides, `gbsBindCurves.h:269-273, 305-309`) | `changeBounds` : voir Limites |
| `CurveOffset2D<T,Func>` : C + f n, n normale unitaire à gauche ; dérivées de tout ordre | `curveoffset.h:158-194` | Farouki et Neff 1990, Maekawa 1999, récurrences de Leibniz (en-tête l. 6-17) | `tests_curves.cpp` « curve2d_rational_offset », « curve2d_offset », « curve2d_offset_functor » ; `tests_offsets.cpp` « offset_curves » (ordres 1 à 3 contre différences finies, 1e-6) | `test_BSCurve.py::test_offset` | `gbs.CurveOffset2d_bs(crv, BSCfunction)`, `gbs.CurveOffset2d_func(crv, callable(u, d))` ; `basisCurve`, `offset`, pickle (`gbsBindCurves.cpp:13-65`) | News l. 30 |
| `CurveOffset3D<T,Func>` : C + f n, n = D × C' / |D × C'| pour une direction fixe D ; `direction()` | `curveoffset.h:204-235` | idem | `tests_curves.cpp` « curve3d_rational_offset » ; `tests_offsets.cpp` « offset_curves » (cercle : 1e-12 jusqu'à l'ordre 3) | aucun | `gbs.CurveOffset3d_bs(crv, BSCfunction, direction)` ; pas de variante `_func` | News l. 30 (dérivées fausses avant correction) |
| `offset_detail::binomial`, `unit_derivatives`, `offset_value` (internes) : dérivées de M/|M| par récurrence ; `std::domain_error` où la tangente s'annule, sauf le point d'une extrémité à pôles confondus | `curveoffset.h:34, 49, 87` | idem | « offset_curves » (cas de la tangente nulle et de la tangente le long de D) | — | — | seuil 1e-10 codé en dur l. 96-98 |

Le type `Func` doit être appelable `f(u, d)` (valeur et dérivées de la loi de décalage) : `BSCfunction<T>`, lambda ou `std::function<T(T, size_t)>`.

### Surface de révolution (`gbs/surfaceofrevolution.h`, 102 l., namespace `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `SurfaceOfRevolution<T>(crv2d, ax2, a1=0, a2=2π)` : méridienne 2D tournée autour de l'axe ; u est le paramètre de la courbe, v l'angle ; constructeurs depuis `shared_ptr<Curve<T,2>>`, `BSCurve<T,2>`, `CurveOnSurface<T,2>` | `surfaceofrevolution.h:27-46` | — | `tests_surfaces.cpp` « surface_of_revolution » (tracé), « surface_of_revolution_f », « surface_of_revolution_derivates » (1e-6) | aucun | `gbs.SurfaceOfRevolution(crv, ax=repère z, a1=0., a2=2π)`, copie, pickle, `__repr__` (`gbsBindSurfaces.cpp:17-56`) | « News l. 249 » |
| `value(u, v, du, dv)` : `v` ramené modulo 2π ; dérivées en v par rotations de π/2 | `surfaceofrevolution.h:56` | — | « surface_of_revolution_derivates » (ordres (1,0) et (0,1)) | — | `value` hérité | pas de contrôle de bornes |
| `bounds()`, `basisCurve()`, `transformation()`, `axis()`, `axis2()` | `surfaceofrevolution.h:88-100` | — | — | — | `bounds` hérité ; accesseurs absents | — |

Convention de la méridienne (lue dans le test « surface_of_revolution_derivates », `tests_surfaces.cpp:99-119`) : la première coordonnée de la courbe 2D va le long de l'axe, la seconde est le rayon, porté par la direction de référence du repère. Avec le segment (0, r) → (l, r) et le repère z : S(0, 0) = (r, 0, 0), S_u = (0, 0, 1), S_v = (0, 1, 0).

### Surfaces décalées (`gbs/offsets.h`, 621 l., namespace `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `offset_points(f_ep, cl_srf, u, v)` : grille de points S + f(u,v) n, en parallèle | `offsets.h:55` | — | aucun (noyau repris par `bench/bench_parallel.cpp:129`) | — | — | News l. 201 |
| `offset_approx(f_ep, cl_srf, nu, nv)` : approximation B-spline d'un décalage variable, sur les nœuds et degrés de la surface de base | `offsets.h:86` | moindres carrés (`approx`, autre thème) | aucun | — | — | pour une base rationnelle, voir Limites |
| `OffsetSurface<T>(s, d)` : S + d n, dérivées exactes de tout ordre ; `basis()`, `distance()`, `bounds`, `has_second_derivatives`, `value`, `derivatives` | `offsets.h:221-300` | règle de Leibniz sur N = S_u × S_v, |N|², N = |N| n ; NURBS Book § 4.5 ; Maekawa 1999 (en-tête l. 7-26) | `tests_offsets.cpp` « exact_derivatives_against_the_primitives » (ordre 3, 1e-11 relatif), « exact_derivatives_of_b_splines », « nurbs_primitives », « apex_through_the_centre », « intersections », « contact_of_offset_spheres » | `test_primitives.py::test_offset_surfaces` | `gbs.OffsetSurface(basis, distance)`, `basis()`, `distance()` (`gbsBindSurfaces.cpp:155-159`) | `brep4_pr03_offset_surfaces.md` ; `base_utilities.md` § 3.4, § 4.1 |
| `OffsetMargin<T>` : {marge, (u, v)} | `offsets.h:304` | — | « fold » | `test_offset_surfaces` | rendu en tuple | — |
| `surface_flat_knots(s)` : nœuds plats U et V d'une B-spline ou de la base d'un décalage, `nullopt` sinon | `offsets.h:385` | — | indirect | — | — | utilisé par `gbs-brep/closure.h` |
| `offset_margin(s, d, box)` : plus petite valeur de 1 - d k sur les courbures principales, et où | `offsets.h:408` | échantillonnage (33 valeurs par direction, 4 par intervalle de nœuds) puis recherche par motif jusqu'à 1e-6 d'un pas (commentaire l. 396-405) | « fold », « folds_of_primitives_on_their_box » | `test_offset_surfaces` | `gbs.offset_margin(surface, distance, box=None)` rend `(margin, (u, v))` ; `box` facultatif en Python, obligatoire en C++ | — |
| `ExactOffset<T>` : {surface, dv} avec S'(u, v + dv) = S(u, v) + d n | `offsets.h:453` | — | « exact_offsets » | `test_offset_surfaces` | rendu en tuple | — |
| `torus_offset_cos_min(R, r, d)` : limite de la partie régulière du décalage d'un tore | `offsets.h:487` | — | « folds_of_primitives_on_their_box » (indirect) | — | — | utilisé par le lecteur STEP |
| `cone_offset_apexes(R, a, d)` : sommets d'un cône et de son décalage | `offsets.h:502` | — | idem | — | — | idem |
| `primitive_offset(s, d, tol, box)` : décalage exact d'une primitive (plan, cylindre, sphère, cône, tore), vérifié en 4 points ; `nullopt` s'il se replie | `offsets.h:517` | formes closes | « exact_derivatives_against_the_primitives », « folds_of_primitives_on_their_box », « exact_offsets » | indirect | — | News l. 21 |
| `offset_surface(s, d, tol, box, fold=1e-9)` : décalage exact quand c'est possible, `OffsetSurface` sinon, `nullopt` s'il se replie | `offsets.h:603` | — | « exact_offsets » | `test_offset_surfaces` | `gbs.offset_surface(surface, distance, tol=1e-7, box=None)` rend `(surface, dv)` ou `None` ; `fold` non exposé ; `tol` sans défaut en C++ | — |
| `offset_detail::lengths`, `regular`, `clear`, `Scratch`, `offset_derivatives`, `margin_at`, `samples`, `cos_range` (internes) | `offsets.h:110-205, 310-475` | — | via les précédents | — | — | seuils 1e-10 et 1e-4 codés en dur |

### NURBS exactes des coniques et des surfaces élémentaires (`gbs/bselementary.h`, 323 l., namespace `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `ellipse_arc_parameter(theta1, theta2, theta)` : paramètre du point d'angle θ sur un arc construit de θ1 à θ2 (exact) | `bselementary.h:120` | forme close (commentaire l. 126) | `tests_bselementary.cpp` « circle_arcs » (1e-12) | `test_elementary.py::test_arcs` | `gbs.ellipse_arc_parameter(theta1, theta2, theta)` | — |
| `ellipse_arc_angle(theta1, theta2, u)` : réciproque | `bselementary.h:135` | idem | « circle_arcs » | `test_arcs` | `gbs.ellipse_arc_angle(theta1, theta2, u)` | — |
| `build_ellipse_arc(r1, r2, θ1, θ2, O, X, Y)` : arc d'ellipse exact en toute dimension, X et Y non normés | `bselementary.h:153` | NURBS Book § 7.5 : n = ⌈Δ/90°⌉ segments quadratiques rationnels (en-tête l. 10-11) | « ellipse_arcs » | — | — | — |
| `build_ellipse_arc(r1, r2, θ1, θ2, ax2)` : dans un repère STEP | `bselementary.h:169` | idem | « ellipse_arcs », « invalid_arguments » | `test_arcs` | `gbs.build_ellipse_arc(radius1, radius2, theta1, theta2, ax=repère z)` | défaut `ax` ajouté en Python |
| `build_circle_arc(r, θ1, θ2, ax2)` : arc de cercle 3D | `bselementary.h:181` | idem | « circle_arcs » (1e-13, cercle complet et angles négatifs) | `test_arcs` | `gbs.build_circle_arc(radius, theta1, theta2, ax=repère z)` | idem |
| `build_circle_arc(r, θ1, θ2, O={})` : arc de cercle 2D | `bselementary.h:190` | idem | « circle_arcs » | `test_arcs` | `gbs.build_circle_arc(radius, theta1, theta2, center)` | `center` sans défaut en Python (défaut `{}` en C++) |
| `build_revolution(generatrix, axis, θ1=0, θ2=2π)` : surface de révolution rationnelle exacte d'une B-spline 3D ; u l'angle, v le paramètre de la génératrice | `bselementary.h:205` | idem (arc unité par pôle) ; STEP `surface_of_revolution` | « revolution » (1e-12, rangée dégénérée sur l'axe) | `test_revolution_extrusion_and_elementary_surfaces` | `gbs.build_revolution(generatrix, axis, theta1=0., theta2=2π)` pour `BSCurve3d` et `BSCurveRational3d` | 3D seulement |
| `build_extrusion(crv, V, v1=0, v2=1)` : extrusion linéaire exacte, degré 1 en v, rationnelle si la courbe l'est | `bselementary.h:238` | STEP `surface_of_linear_extrusion` | « extrusion » | idem | `gbs.build_extrusion(crv, V, v1=0., v2=1.)` en 2D et 3D, rationnel ou non | — |
| `build_cylinder(R, ax, v1, v2, θ1=0, θ2=2π)` | `bselementary.h:264` | extrusion d'un arc ; STEP `cylindrical_surface` | « elementary_surfaces » | idem | `gbs.build_cylinder(R, ax, v1, v2, theta1=0., theta2=2π)` | R non contrôlé ici mais par `build_circle_arc` |
| `build_cone(R, semi_angle, ax, v1, v2, θ1, θ2)` | `bselementary.h:277` | révolution d'un segment ; STEP `conical_surface` | « elementary_surfaces », « invalid_arguments » | idem | `gbs.build_cone(R, semi_angle, ax, v1, v2, ...)` | sommet : côté dégénéré |
| `build_sphere(R, ax, θ1, θ2, v1=-π/2, v2=π/2)` | `bselementary.h:297` | révolution d'un méridien ; STEP `spherical_surface` | « elementary_surfaces » | idem | `gbs.build_sphere(R, ax=repère z, ...)` | défaut `ax` ajouté en Python |
| `build_torus(R, r, ax, θ1, θ2, v1=0, v2=2π)` | `bselementary.h:314` | révolution d'un cercle ; STEP `toroidal_surface` | « elementary_surfaces » | idem | `gbs.build_torus(R, r, ax=repère z, ...)` | R non contrôlé (tore à fuseau admis) |
| `elementary_detail::UnitArcPole`, `arc_segments`, `unit_arc`, `homogeneous`, `unit`, `frame`, `check_positive` (internes) | `bselementary.h:30-113` | — | via les précédents | — | — | tolérances 1e-12 (tour complet) et 1e-9 (nombre de segments) codées en dur l. 45-47 |

### Primitives analytiques (`gbs/primitives.h`, 590 l., namespace `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `Frame3<T>` : repère orthonormé d'un `ax2` ; `ax()`, `moved(f)`, `radial(u, d)` | `primitives.h:75-109` | — | `tests_primitives.cpp` « rigid_moves », « invalid_arguments » | — | — | `step_p1_primitives.md` |
| `ElementaryCurve<T>` : courbe analytique 3D sur un intervalle fini ; `bounds`, `parameter(p)`, `to_nurbs()`, `nurbs_parameter(t)`, `moved(f)`, `reversed()` | `primitives.h:128-150` | — | « curves » | `test_primitives.py::test_curves` | `gbs.ElementaryCurve` : `parameter`, `to_nurbs`, `nurbs_parameter`, `reversed` ; `moved` absent | — |
| `LineCurve<T>(origin, vector, t1, t2)` : C(t) = O + t V (V non normé) ; `origin()`, `vector()` | `primitives.h:154-190` | STEP `line` | « curves » | `test_curves` | `gbs.LineCurve(origin, vector, t1, t2)`, `origin()`, `vector()` | — |
| `EllipseCurve<T>(r1, r2, frame ou ax2, t1=0, t2=2π)` : `frame()`, `radius1()`, `radius2()`, `is_circle()` | `primitives.h:194-243` | STEP `ellipse` | « curves » | `test_curves` | `gbs.EllipseCurve(r1, r2, ax, t1=0., t2=2π)`, `radius1`, `radius2`, `is_circle` ; constructeur `Frame3` et `frame()` absents | — |
| `ElementarySurface<T>` : surface analytique sur une boîte finie ; `bounds`, `frame`, `parameters(p)`, `to_nurbs()`, `nurbs_parameters(u, v)`, `moved(f)`, `with_box(box)`, `periods()`, `iso_u(u, v1, v2)`, `iso_v(v, u1, u2)` | `primitives.h:251-310` | — | « surfaces_are_their_exact_nurbs » (1e-11), « inverse_and_iso_lines », « rigid_moves » | `test_primitives.py::test_surfaces` | `gbs.ElementarySurface` : `parameters`, `to_nurbs`, `nurbs_parameters`, `iso_u` ; `iso_v`, `moved`, `with_box`, `periods`, `frame` absents | — |
| `Plane<T>(frame ou ax2, box)` : S = O + u X + v Y | `primitives.h:314-356` | STEP `plane` | « surface_formulas », « derivatives » | `test_surfaces` | `gbs.Plane(ax=repère z, box=[0,1,0,1])` | — |
| `CylindricalSurface<T>(radius, frame ou ax2, box)` ; `radius()` | `primitives.h:360-403` | STEP `cylindrical_surface` | idem | `test_surfaces` | `gbs.CylindricalSurface(radius, ax=repère z, box=[0, 2π, 0, 1])`, `radius()` | — |
| `ConicalSurface<T>(radius, semi_angle, frame ou ax2, box)` ; `radius()`, `semi_angle()` | `primitives.h:407-462` | STEP `conical_surface` | idem ; « inverse_beyond_apex_and_spindle » | `test_surfaces` | `gbs.ConicalSurface(radius, semi_angle, ax=..., box=[0, 2π, 0, 1])` | demi-angle nul refusé (l. 417) |
| `SphericalSurface<T>(radius, frame ou ax2, box)` ; `radius()` | `primitives.h:466-521` | STEP `spherical_surface` | idem | `test_surfaces` | `gbs.SphericalSurface(radius, ax=..., box=[0, 2π, -π/2, π/2])` | — |
| `ToroidalSurface<T>(major, minor, frame ou ax2, box)` ; `major_radius()`, `minor_radius()` | `primitives.h:525-589` | STEP `toroidal_surface` | idem ; « inverse_beyond_apex_and_spindle » | `test_surfaces` | `gbs.ToroidalSurface(major, minor, ax=..., box=[0, 2π, 0, 2π])` | grand rayon non contrôlé |
| `primitives_detail::two_pi`, `dcos`, `dsin`, `wrap`, `meridian` (internes) | `primitives.h:47-61, 112` | — | — | — | — | — |

Les défauts des constructeurs Python (repère z, boîtes) n'existent pas en C++, où le repère et la boîte sont obligatoires (`gbsBindSurfaces.cpp:132-152`).

### Transformations (`gbs/transformpoints.h` 270 l., `gbs/transform.h` 234 l., namespace `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `add_dimension(pt, val=0)` : ajoute une coordonnée à un point | `transformpoints.h:18` | — | `tests_transform.cpp` « base_change » | — | — (les `add_dimension` de Python portent sur les courbes et surfaces, autre thème) | — |
| `add_dimension_homogeneous(pt, val=0)` : ajoute `w·val` avant le poids d'un pôle homogène | `transformpoints.h:32` | — | aucun direct | — | — | News l. 151 |
| `translate(x, v)`, `translated(x, v)` : point | `transformpoints.h:43, 61` | — | « transform_point » | aucun | `gbs.translated(pt, vec)` en 3D seulement | surcharges « pôle rationnel » l. 50 et 67 : voir Limites |
| `rotate(x, a)`, `rotated(x, a)` : point 2D autour de l'origine | `transformpoints.h:75, 93` | — | « transform_point » | aucun | — | — |
| `rotate(x, a, O)`, `rotated(x, a, O)` : point 2D autour de O | `transformpoints.h:85, 101` | — | aucun | aucun | `gbs.rotate(pt, angle, center=[0,0])`, `gbs.rotated(pt, angle, center=[0,0])` | — |
| `rotate(x, a, ax)`, `rotated(x, a, ax)` : point 3D autour d'un axe passant par l'origine | `transformpoints.h:109, 123` | formule de Rodrigues (déduit, non cité dans le code) | « transform_point » (axes x, y, z) | aucun | `gbs.rotated(pt, angle, ax=[0,0,1])` | l'axe est normé (`adim`) |
| `scaled(x, s, center)`, `scale(x, s, center)` : homothétie | `transformpoints.h:131, 137` | — | « transform_point » | aucun | `gbs.scaled(pt, s, center)`, `gbs.scale(pt, s, center)` en 2D et 3D | — |
| `scale(x, s, coord, center)`, `scaled(x, s, coord, center)` : affinité sur une coordonnée | `transformpoints.h:143, 149` | — | « transform_point » | — | — | — |
| `build_trf_loc_and_matrix(R)`, `build_trf_matrix(O, P)`, `build_trf_matrix(R)` : translation et matrice 3×3 ou 4×4 d'un repère `ax2` | `transformpoints.h:169, 185, 203` | — | « base_change » | — | — | le repère n'est pas orthonormalisé |
| `build_trf_loc_and_matrix(R_from, R_to)`, `build_trf_matrix(R_from, R_to)` : changement de repère | `transformpoints.h:210, 222` | — | « base_change » | — | — | voir Points d'attention |
| `transform(pt, Loc, M)`, `transformed(pt, Loc, M)`, `transform(pt, M4)`, `transformed(pt, M4)` : point 3D | `transformpoints.h:229-270` | — | « base_change » | — | — | — |
| `transform(geo, trf)` : applique un foncteur aux pôles de `BSCurve`, `BSCurveRational`, `BSSurface`, `BSSurfaceRational` (pôles cartésiens pour le rationnel, poids conservés) | `transform.h:12, 25, 43, 56` | — | via `translate`, `rotate`, `scale` | — | — | exécution parallèle `GBS_PAR_EXEC` sans seuil |
| `transform(BSCurveGeneral<T,3,r>&, Matrix4)`, `transform(BSSurfaceGeneral<T,3,r>&, Matrix4)` | `transform.h:74, 80` | — | aucun | — | — | voir Limites (ne compile pas) |
| `transformed(geo, trf)` : copie transformée | `transform.h:88` | — | aucun | — | — | — |
| `rotate(geo, a)` (2D), `rotate(geo, a, ax)` (3D) : gabarit sur tout type accepté par `transform` | `transform.h:96, 102` | — | « transform_BSCurve », « transform_BSCurveRational » | aucun | `gbs.rotate(crv, angle)` pour `BSCurve2d` ; `gbs.rotate(crv, angle, axis)` pour `BSCurve3d` ; `gbs.rotate(srf, angle, axis)` pour `BSSurface3d` (`gbsbind.cpp:593-604`) | rationnel non exposé |
| `translate(crv, v)` : `BSCurve`, `BSCurveRational` | `transform.h:180, 187` | — | « transform_BSCurve », « transform_BSCurveRational » | aucun | `gbs.translate(crv, vec)` pour `BSCurve2d`, `BSCurve3d` | pas de surcharge pour les surfaces |
| `scale(geo, s, center)` : `BSCurve`, `BSCurveRational`, `BSSurface`, `BSSurfaceRational` | `transform.h:194, 201, 222, 230` | — | « transform_BSCurve » | aucun | `gbs.scale(crv, s, center)` pour `BSCurve2d/3d`, `gbs.scale(srf, s, center)` pour `BSSurface2d/3d` | rationnel non exposé |
| `scale(crv, s, coord, center)` : `BSCurve`, `BSCurveRational` | `transform.h:208, 215` | — | « transform_BSCurve » | — | — | pas de surcharge pour les surfaces |

### Concepts et invariants

- **Gabarits.** Toutes les classes sont paramétrées par `T` (flottant, `static_assert` `bscurve.h:30`) et `dim`. Les primitives, `OffsetSurface` et `SurfaceOfRevolution` sont en 3D seulement. Les tests couvrent `float`, `double` et `long double` (`tests_bscurve.cpp` « perf_float », « perf_double », « perf_long_double »).
- **Stockage des nœuds.** Une B-spline garde des nœuds **plats** (`m_knotsFlats`, `bscurve.h:343`). Les constructeurs acceptent aussi (nœuds, multiplicités) et aplatissent (`flat_knots`, `bscurve.h:361`). `knots()` et `mults()` reconstruisent la forme compacte.
- **Validité à la construction.** `check_curve` impose des nœuds croissants, `p + 1 + np == #nœuds` et `np >= p + 1` ; sinon `std::invalid_argument` (`bscurve.h:364`, `bssurf.h:441-446`). Les nœuds serrés aux extrémités ne sont pas exigés par `check_curve` (seul `bezier_poles` les exige, `bscurve.h:258-260`).
- **Pôles rationnels.** Stockés en coordonnées **homogènes**, le poids en dernière composante : `(w x1, ..., w xn, w)` (`bselementary.h:77-85` ; `transformpoints.h:27-29` ; News l. 150-151). `poles()` rend ces pôles homogènes ; `polesProjected()` rend les pôles cartésiens et `weights()` les poids (`bscurve.h:758-769`, `bssurf.h:1153-1169`). Les constructeurs à pôles de dimension `dim + 1` attendent des pôles homogènes ; ceux à pôles de dimension `dim` plus un vecteur de poids font la conversion.
- **Rangement des pôles d'une surface.** Un seul vecteur, **U le plus rapide** : indice `i + nPolesU * j` (`bssurf.h:746` ; test « ctor », commentaire « Pij avec i inner loop » ; `NURBS_AUDIT.md` l. 75). `polesU(j)` rend la rangée j, `polesV(i)` la colonne i.
- **Bornes et tolérance.** Une B-spline garde ses bornes à part de ses nœuds (`m_bounds`, `bscurve.h:344`), ce qui permet `trim(u1, u2, false)`. L'évaluation lève `OutOfBoundsCurveEval` ou `OutOfBoundsSurfaceUEval/VEval` hors de `[borne - knot_eps, borne + knot_eps]` (`bscurve.h:695`, `bssurf.h:1104-1107`), avec `knot_eps = 100 × epsilon`, soit 2,2e-14 en `double` (`gbsconstants.h:28`). Ces exceptions dérivent de `std::domain_error` (`exceptions.h:8`).
- **Bornes infinies.** `Line` et `CurveExtended` rendent `{lowest(), max()}` (`curveline.h:47`, `curveextended.h:152`). Les fonctions qui échantillonnent les bornes lèvent `std::invalid_argument` sur un tel intervalle (News l. 152 ; test « line_negative_parameter »).
- **Dérivées.** `value(u, d)` rend la dérivée d'ordre d par rapport au paramètre. `derivatives` rend tous les ordres en un appel ; les B-splines la redéfinissent par un évaluateur en une passe (`bscurve.h:702, 750`, `bssurf.h:822`). `d_dm`, `d_dm2` (courbes) et `d_dmu`, `d_dmv`, `d_dmu2`, `d_dmv2` (surfaces) dérivent par rapport à l'abscisse curviligne.
- **Évaluation en lot.** `values`, `d_dms` et analogues passent par `transform_threshold` : parallèle à partir de `parallel_min_size = 1000` éléments (`gbsconstants.h:91`), séquentiel en dessous ; résultat identique bit à bit quel que soit le nombre de fils (`execution.h:60-63`). Sur les plates-formes sans politiques d'exécution (libc++ d'Apple), tout est séquentiel (`execution.h:64-66`).
- **Sûreté des fils.** Les méthodes `const` d'évaluation ne modifient aucun état (aucun membre `mutable` dans les en-têtes lus) ; c'est ce qui autorise l'évaluation parallèle. Les méthodes d'édition ne sont pas protégées (déduit de la lecture, non écrit dans le code).
- **Courbes composées par pointeur.** `CurveTrimmed`, `CurveComposite`, `CurveExtended`, `CurveReversed`, `CurveReparametrized`, `CurveOffset`, `CurveOnSurface`, `SurfaceOfRevolution` et `OffsetSurface` tiennent leur base par `std::shared_ptr` : la base est partagée, pas copiée. Les constructeurs qui prennent une `BSCurve` ou une `BSSurface` par valeur en font une copie (`curveonsurface.h:21`, `curveoffset.h:128`, `surfaceofrevolution.h:41`).
- **Paramétrisation STEP.** `bselementary.h` et `primitives.h` suivent ISO 10303-42 dans un repère `ax2 = {origine, axe, direction de référence}` rendu orthonormé (Y = Z × X) (`primitives.h:9-18`, `bselementary.h:97-105`). Formules : en-tête de `primitives.h`.
- **Paramètre d'un arc NURBS.** Les nœuds d'un arc sont les limites des segments **en radians** ; le paramètre vaut l'angle aux nœuds seulement. Entre deux nœuds, `ellipse_arc_parameter` et `ellipse_arc_angle` convertissent exactement (`bselementary.h:10-13`). Une primitive, elle, est paramétrée par l'angle partout ; `nurbs_parameter(s)` fait le passage vers sa NURBS (`primitives.h:23-25`).
- **Deux conventions de révolution.** `build_revolution` : u est l'angle, v le paramètre de la génératrice 3D (`bselementary.h:201-202`). `SurfaceOfRevolution` : u est le paramètre de la méridienne 2D, v l'angle (`surfaceofrevolution.h:50-51`).
- **Domaine fini des primitives.** Toute primitive a un intervalle ou une boîte finis donnés à la construction ; les angles ne sont pas restreints à [0, 2π] (un arc de 5,9 à 6,6 rad traverse 0) (`primitives.h:20-22`). `parameters(p)` rend l'angle dans le tour de la boîte (`primitives.h:258`).
- **Décalages.** Courbe : P = C + f n, n à gauche de C dans le plan, n = D × C' / |D × C'| dans l'espace (`curveoffset.h:6-12`). Surface : P = S + d n, n = S_u × S_v normé ; régulier tant que 1 - d k > 0 pour les deux courbures principales (`offsets.h:7-26`).
- **Transformations.** Elles agissent sur les pôles. Pour une géométrie rationnelle, les pôles sont projetés, transformés, puis repondérés (`transform.h:27-39`) : correct pour une application affine.
- **Exceptions.** `std::invalid_argument` (construction invalide, arguments des arcs et primitives), `std::out_of_range` (`pole`), `std::length_error` (`copyPoles`, `movePoles`, `copyKnots`), `std::domain_error` (hors bornes, normale indéfinie d'un décalage), `std::runtime_error` (ordres de dérivation non implémentés).

### Limites connues

- `CurveOnSurface::value(u, 2)` : le terme en dérivée seconde de la courbe 2D est `d2u_ * D1U + d2u_ * D1V` ; le second facteur devrait être `d2v_` (`curveonsurface.h:57`). La dérivée seconde est donc fausse dès que la courbe 2D a une accélération en v différente de celle en u. Aucun test ne vérifie les dérivées de cette classe (déduit de la lecture ; `tests_curves.cpp` « curve_on_surface » ne contient aucune assertion numérique).
- `CurveOnSurface` et `CurveReparametrized` : dérivées d'ordre > 2 non implémentées, `std::runtime_error("Not implemented yet.")` (`curveonsurface.h:62`, `curvereparametrized.h:40`).
- `BSCurve2d_f` n'est pas un type utilisable à cause de la ligne `template` orpheline (`bscurve.h:827`) (déduit).
- `BSSurfaceGeneral::pole(i, j)` calcule `j + i * nPolesU()` (`bssurf.h:680-681`). Le premier indice parcourt donc V et le second U, alors que le commentaire annonce « i : index in the U direction ». Aucun test n'appelle cette méthode (déduit).
- `BSSurfaceGeneral::info()` déclare ses rangées en `std::array<T, dim>` et y range `polesU(j)` de dimension `dim + rational` (`bssurf.h:478-481`) ; le constructeur depuis `BSSurfaceInfo<T, dim>` a le même décalage (`bssurf.h:456`). Les deux ne peuvent pas compiler pour une surface rationnelle (déduit ; seul le cas non rationnel est testé, `tests_bssurftools.cpp`).
- `polesU(j)` est `noexcept` et annonce rendre la dernière rangée en cas de dépassement ; pour `j > nPolesV()`, `std::next(m_poles.begin(), j * n)` sort du vecteur (`bssurf.h:717-727`) (déduit).
- `BSCurveGeneral::reversed()` copie par le constructeur de conversion, qui reconstruit la courbe depuis ses nœuds (`bscurve.h:616-617, 692`) : une courbe restreinte par `trim(u1, u2, false)` perd ses bornes (déduit). `reverse()` en place les conserve (test « reverse_keeps_exact_ends »).
- `copyKnots` ne revalide pas les nœuds (`bscurve.h:582-589`).
- `insertKnots` et `removeKnot` (méthodes) n'ont aucun test direct ; `insertKnots` porte un TODO d'efficacité (`bscurve.h:494`).
- `reduceDegree`, `reduceDegreeU/V` : non rationnel seulement (`requires(!rational)`, `bscurve.h:677`, `bssurf.h:918`).
- `Curve` : TODO « add bounded curves », `changeBounds` et `bounded` en commentaire dans l'interface (`bscurve.h:34, 93-94`).
- `Circle::setR` change `r` mais pas le vecteur de départ `ax_[2]`, de norme r, que `value` utilise (`curvecircle.h:16, 36, 69`) : la propriété `r` de `gbs.Circle2d` ne change pas la géométrie (déduit, non testé).
- `Circle(r, ax1)` choisit la direction de départ sur l'axe de coordonnée où la composante de l'axe est la plus petite (`min_element`, sans valeur absolue) et ne l'orthogonalise pas (`curvecircle.h:17-23`). Le résultat n'est un cercle de rayon r que pour un axe aligné sur un axe de coordonnées (déduit ; les tests n'utilisent que de tels axes). `Circle(r, ax2)` ne rend pas non plus la direction de référence orthogonale à l'axe.
- `Circle` n'accepte que les dimensions 2 et 3 (`curvecircle.h:10`) et ne contrôle pas ses bornes.
- `CurveComposite::value` : pour `u` sous la borne basse, `std::next(pos, -1)` recule avant le début du vecteur (`curvecomposite.h:31-39`) ; pas de contrôle de bornes ; liste vide refusée par `assert` seulement (l. 16) (déduit).
- `CurveOffset::changeBounds` appelle `p_crv_->changeBounds(b)` sur un `Curve<T,dim>` qui n'a pas cette méthode (`curveoffset.h:136-139`) : ne compile pas si on l'instancie (déduit).
- Courbes décalées : `std::domain_error` là où la tangente s'annule ou suit la direction D, sauf pour le point d'une extrémité à pôles confondus (`curveoffset.h:79-104`). Seuil 1e-10 codé en dur.
- `SurfaceOfRevolution::value` ne contrôle pas les bornes et ramène `v` modulo 2π (`surfaceofrevolution.h:59`) ; le défaut `a2 = 2. * std::numbers::pi` est un `double` quel que soit `T` (l. 27) ; pas de `derivatives` en une passe ; méridienne 2D seulement.
- `OffsetSurface` : près d'un point dégénéré (à moins de 1e-4 des bornes), les dérivées sont extrapolées par une cubique sur quatre points, à environ 1e-7 de leur limite (`offsets.h:211-218`) ; `std::domain_error` si aucune direction ne convient (l. 253). Sur une base sans dérivées secondes : dérivées premières par différences centrées (pas 1e-6 des bornes), `std::runtime_error` au-delà (`offsets.h:256-284`).
- `offset_margin` : un repli plus étroit qu'un pas d'échantillonnage autour d'un échantillon qui n'est pas parmi les 4 plus bas peut être manqué (`offsets.h:404-405`).
- `primitive_offset` : validé en 4 points seulement, à `tol` (`offsets.h:577-589`).
- `offset_points`, `offset_approx` : aucun test. `offset_approx` sur une base rationnelle construit une `BSSurfaceRational` avec les pôles 3D rendus par `approx` (`offsets.h:98-107`), ce qui ne correspond à aucun constructeur à 5 arguments de pôles 3D (déduit : ne compile pas pour `rational = true`).
- `build_revolution` : génératrice 3D seulement ; un arc ne dépasse pas 2π (`bselementary.h:45-46`).
- `ConicalSurface` refuse un demi-angle nul et un rayon négatif (`primitives.h:417`) ; `ToroidalSurface` ne contrôle pas le grand rayon (`primitives.h:535`). `EllipseCurve::is_circle` compare par égalité exacte (l. 213).
- `transform(BSCurveGeneral<T,3,r>&, Matrix4)` et son analogue surface : le foncteur rend le résultat d'un `transform(pt, M)` qui rend `void` sur un point constant, et l'appel interne passe une `BSCurveGeneral` là où les surcharges attendent `BSCurve` ou `BSCurveRational` (`transform.h:73-84`). Ne compile pas si on l'instancie ; aucun test (déduit).
- `translate` et `translated` pour un pôle rationnel (`transformpoints.h:49-58, 66-72`) : `dim` n'est pas déductible, et `translated` annonce un retour de dimension `dim` pour une valeur de dimension `dim + 1` (déduit ; non testé).
- `transform.h` : large bloc de surcharges en commentaire (l. 107-177) ; pas de `translate` pour les surfaces, pas de `scale` par coordonnée pour les surfaces.
- `rotate(x, a, ax)` tourne autour d'un axe passant par l'origine ; pas de variante avec un point de l'axe en 3D (`transformpoints.h:108-120`).
- Python, fonctions « en place » sur un point (`gbs.rotate(pt, ...)`, `gbs.scale(pt, ...)`) : pybind11 convertit la liste en `std::array` par copie, l'appelant ne voit donc aucun changement (déduit ; `gbsbind.cpp:581-584, 611-616`). Seules les formes `rotated`, `scaled`, `translated` sont utiles sur un point.
- Python : rien en `float` ; pas de `CurveComposite`, `smooth_spans`, `bezier_poles`, `insertKnots`, `movePoles`, `info`, `derivatives`, `order`, `isRational`, `boundsU/V`, `tangent`, `transform`, `transformed`, matrices de changement de repère, `primitive_offset`, `Frame3`, `iso_v`, `with_box`, `periods`, `moved`. Transformations exposées pour les B-splines non rationnelles seulement.
- Python, liaisons sans aucun test pytest : `d_dm`/`d_dm2`, `d_dmu`..., `Circle2d`, `Circle3d`, `SurfaceOfRevolution`, `CurveTrimmed`, `CurveReversed`, `CurveReparametrized`, `CurveOffset2d_bs`, `CurveOffset3d_bs`, `BSSfunction`, `BSSurfaceRational*`, `removeKnot`, `translate`/`rotate`/`scale`, pickle (aucune occurrence dans `python/tests/`).

### Performances

Chiffres trouvés (machine : 64 fils, Linux 6.8, clang 22.1.7 `-O3`, OCCT 8.0.0, CPython 3.11.13, numpy 2.4.3, scipy 1.16.1 ; `bench/COMPARE_AUDIT.md` l. 49-59 ; dernier commit de ces fichiers : 2026-06-19).

- **Évaluation d'une courbe, appel par appel, C++** (`bench/results_compare_occt.txt` [1]) : 1 000 000 points en 31,5 ms contre 134,3 ms pour OCCT (4,3 fois plus rapide). `COMPARE_AUDIT.md` l. 99-104 donne 32,1 ms contre 133,6 ms.
- **Évaluation en lot, C++** (`results_compare_occt.txt` [2] à [6]) : courbe, 1 000 000 points : 10,4 ms (OCCT 136,0 ms) ; dérivée première 7,6 ms (99,0 ms) ; dérivée seconde 10,2 ms (98,3 ms) ; surface, 1 000 000 points : 8,6 ms (231,7 ms) ; dS/du : 9,4 ms (291,2 ms). OCCT est mesuré en boucle scalaire, il n'a pas d'API en lot.
- **Insertion d'un nœud** (copie comprise) : 20 000 répétitions en 6,6 ms contre 38,0 ms pour OCCT ([9]).
- **Élévation de degré** (copie comprise) : 5 000 répétitions en 280 ms contre 150 ms pour OCCT : gbs est 1,8 fois plus lent ([10] ; `COMPARE_AUDIT.md` l. 204-206 note que la copie fausse peut-être la mesure).
- **Python, courbe, en lot** (`bench/python/results_curve.md`) : 1 000 000 points, d = 0 : 92,0 ms (scipy 56,0 ms) ; d = 1 : 101,2 ms (58,3 ms) ; d = 2 : 100,4 ms (58,9 ms). geomdl : 1 264 ms pour 100 000 points.
- **Python, courbe, appel par appel** (même fichier) : 10 000 appels en 5,4 ms contre 24,2 ms pour scipy.
- News l. 200-202 : évaluateur sans allocation en O(p²), dérivées de courbe environ 12 fois plus rapides qu'avant, évaluation en lot parallèle (12 à 30 fois OCCT), retour numpy sans passage par des listes Python (environ 10 fois à 1 M de points). `python/np_points.h:9` : environ 500 ms contre 11 ms pour N = 1e6 avant correction.
- News l. 135 : `bezier_poles` (A5.6) fait passer le booléen d'un cylindre B-spline rationnel avec sa copie de 63 s à 6 s.
- `tests_bscurve.cpp` « perf_long_double », « perf_double », « perf_float » : 10 000 000 évaluations chronométrées et affichées, sans assertion ni chiffre archivé.
- Aucun chiffre trouvé pour les primitives, les NURBS élémentaires, les décalages ni les transformations.

### Exemples et illustrations existants

- `ReadMe.md` : `img/offset2d.png` et `img/foil_offset.png` (décalage 2D variable), `img/curves_on_surface.png` (courbes sur surface). Présents dans `img/` mais non référencés par `ReadMe.md` : `NURBS_circle_arc.gif`, `curves_on_surf.png`, `GBSstructure.png`.
- Tests qui feraient de bons exemples : `tests_bselementary.cpp` « circle_arcs » (arc exact, conversion angle/paramètre), « elementary_surfaces » ; `tests_primitives.cpp` « surfaces_are_their_exact_nurbs », « inverse_and_iso_lines » ; `tests_offsets.cpp` « offset_curves », « exact_offsets », « fold » ; `tests_curves.cpp` « smooth_spans », « line_negative_parameter » ; `tests_bssurf.cpp` « isoUV », « trimU » ; `tests_bscurve.cpp` « reverse_keeps_exact_ends », « bezier_poles » ; `tests_transform.cpp` « transform_BSCurve ».
- Tests Python courts et lisibles : `test_elementary.py::test_arcs`, `test_revolution_extrusion_and_elementary_surfaces` ; `test_primitives.py` (les trois) ; `test_BSCurve.py::test_methods`, `test_offset`, `test_ext` ; `test_BSSurface.py::test_reverse`, `test_ctor` ; `test_CurveOnSurface.py::test_ctor`.
- Tests à tracé (désactivé : `TEST_PLOT_ON` en commentaire, `tests/CMakeLists.txt:6`) réutilisables pour des figures : `tests_curves.cpp` « curve_on_surface » (cercles sur une surface et décalage ondulé), « curve3d_rational_offset », « composite », « circle » ; `tests_surfaces.cpp` « surface_of_revolution » (quatre surfaces de révolution et les axes).
- `docs/sources/theory/` : `continuity.ipynb`, `foils_param.ipynb`, `gordon.ipynb`, `loft.ipynb` ; aucun carnet sur les classes de ce thème. `docs/sources/examples/` : exemples BREP seulement (`gbs_examples.py`, `gallery.py`).
- `gbs-render/examples/` : `vtk_render.cpp`, `vtk_interaction.cpp` (non lus).
- `docs/index.rst` : breathe documente déjà `bscurve.h`, `bssurf.h`, `bselementary.h`, `primitives.h` (et `bscbuild.h`). Non couverts : `offsets.h`, `curveoffset.h`, les autres `curve*.h`, `surfaceofrevolution.h`, `transform.h`, `transformpoints.h`, `curvebreaks.h`, `curvescheck.h`.

### Zone frontière avec la documentation BREP

- `bselementary.h` est inclus par `gbs-brep/sweep.h` (prismes et révolutions exacts), `gbs-io/step/geometry.h` (lecteur STEP), `gbs-io/iges_brep.h`, et par `gbs/primitives.h` (`to_nurbs`).
- `primitives.h` (ou `ElementarySurface`, `ElementaryCurve`) est utilisé par `gbs-brep/` : `blend.h`, `boolean.h`, `classify.h`, `coincident.h`, `edit.h`, `fillet.h`, `offset.h`, `partial.h`, `pcurve.h`, `section.h`, `sweep.h`, `thick.h`, `unify.h` ; par `gbs-io/` : `step/geometry.h`, `step/geometry_writer.h`, `step/reader.h`, `to_nurbs.h`, `iges_brep.h` ; par `gbs/intersect/` : `analytic_surfaces.h`, `curve_surface.h`, `surface_surface.h` ; par `gbs/movingframe.h` et `gbs/offsets.h`.
- `offsets.h` (`OffsetSurface`, `offset_surface`, `primitive_offset`, `surface_flat_knots`) est utilisé par `gbs-brep/closure.h`, `fillet.h`, `offset.h`, `thick.h` et par le lecteur et l'écrivain STEP. `OffsetSurface` vient de `gbs::brep`, qui en garde un alias (News l. 21).
- `smooth_spans` est utilisé par `gbs/bscanalysis.h`, `gbs/intersect/curve_pieces.h` et `gbs-brep/closure.h`.
- `tests_primitives.cpp` « brep_faces_and_solids » teste les primitives dans le modèle BREP (faces naturelles, cylindre fermé, copie placée) : à citer côté BREP plutôt qu'ici.
- Notes de conception liées : `docs/sources/design/step_p1_primitives.md`, `step_writer.md` § 12.1 (citées par `primitives.h:6-7`), `brep4_pr03_offset_surfaces.md`, `step_pr11_offset_surfaces.md`, `base_utilities.md` § 3.4 et § 4.1 (normale aux points dégénérés, retrait de `SurfaceOffset`).

### Points d'attention pour la doc

- **Deux familles pour la même géométrie.** Cercle : `Circle2d`/`Circle3d` (paramètre = angle, `curvecircle.h`), `EllipseCurve` (primitive STEP, intervalle fini), `build_circle_arc` (NURBS exacte, paramètre = angle aux nœuds seulement), et `build_circle`/`build_ellipse` de `bscbuild.h` (autre thème, liés en Python sous `build_circle2d`...). Droite : `Line` (infinie, direction normée) et `LineCurve` (finie, vecteur non normé). Révolution : `SurfaceOfRevolution` (v = angle, méridienne 2D) et `build_revolution` (u = angle, génératrice 3D). La doc doit dire laquelle choisir et signaler l'inversion de u et v.
- **Ordre des arguments incohérent.** `BSCurveRational(poles, knots_flats, weights, deg)` contre `BSSurfaceRational(poles, weights, knots_flatsU, knots_flatsV, degU, degV)` ; et `BSCurveGeneral(poles, weights, knots, mult, p)` contre `BSCurveRational(poles, knots, mults, weights, deg)` (`bscurve.h:375, 731-739`, `bssurf.h:1119`).
- **Casse et noms.** Fichier `curveReversed.h` (majuscule isolée) ; méthodes en camelCase (`knotsFlats`, `insertKnotU`) à côté de snake_case (`has_second_derivatives`, `to_nurbs`, `iso_u`, `poles_begin`) ; `changeBounds` (courbe) contre `changeUBounds`/`changeVBounds` (surface) ; classes `CurveOffset2D` en C++ et `CurveOffset2d_bs` en Python.
- **Fautes dans les textes publics.** « Géneral BSpline », « menber fullfill », « unflated knots », « dulpicate » (`bscurve.h:205, 214, 332, 434`) ; « objectbetwee 2 points » (`curveline.h:12`) ; « insice a container » (`curvescheck.h:7`) ; docstrings Python « Cicle radius », « Offsest » (`gbsBindCurves.cpp:12, 147`) ; test « surface_of_revolution_derivates » ; « Remvove comments » (`tests/CMakeLists.txt:6`).
- **Commentaires inexacts.** `knots()` et `mults()` annoncent un retour par référence constante alors qu'ils rendent une copie (`bscurve.h:436-450`) ; le premier constructeur de `BSCurveGeneral` est dit « non rational definition » mais sert aussi au rationnel avec pôles homogènes (l. 349) ; `BSSurfaceGeneral::pole` (voir Limites) ; `Surface::value` annonce « A const reference » pour un retour par valeur (`bssurf.h:99`) ; `CurveReversed` reprend le commentaire de `CurveExtended` (« The underlying curve to be extended », `curveReversed.h:15`) ; docstring Python de `trimU` : « along V direction » (`gbsBindSurfaces.h:88`).
- **`build_trf_loc_and_matrix(R_from, R_to)`** calcule `P = P_to * P_from` et `Loc = Loc_to - P_to * Loc_from` (`transformpoints.h:216-217`), sans transposer `P_from`. Les tests ne prennent que des repères d'origine nulle et alignés sur les axes (« base_change », dont le dernier bloc n'a pas d'assertion). À vérifier avant de documenter le sens de la transformation.
- **ReadMe.md** : l'exemple Python appelle `gbs.interpolate_cn_3d_d`, nom absent de `python/` (grep) ; « GBS is compatible with OpenCASCADE » alors que le module `gbs-occt` est facultatif.
- **Doublons de liaison.** `Circle2d.value` et `Circle3d.value` sont liés deux fois (`gbsBindCurves.cpp:145, 149, 171-172`) ; `begin`/`end` sont liés sur `CurveNd` et à nouveau sur `BSCurveNd`.
- **`__repr__`** : les classes qui en ont un rendent le JSON de `gbs-io/tojson.h` (`python/repr.h`). `CurveOffset3D` y est écrit avec le type `Curve2dOffset` (`gbs-io/tojson.h:199`, hors thème mais visible depuis `repr`).
- **Ce qui manque de tests** : dérivées de `CurveOnSurface`, valeurs de `CurveReversed`, `CurveExtended` en C++, `CurveComposite::value`, `BSSfunction`, `Circle3d` (valeurs), `pole(i, j)` des surfaces, `insertKnots`, `removeKnot` (méthode), `offset_points`, `offset_approx`, transformations par `Matrix4` des courbes et surfaces, `transformed`, rotation et homothétie des surfaces, et les liaisons Python listées en Limites.
- **Figures utiles.**
  1. Diagramme de la hiérarchie de classes (celui du début de ce fragment), avec les classes qui partagent leur base par pointeur.
  2. Arc de cercle NURBS avec son polygone de contrôle et ses poids (`build_circle_arc` sur 3 segments, test « circle_arcs ») ; `img/NURBS_circle_arc.gif` existe déjà.
  3. Écart entre angle et paramètre sur un arc (courbe de `ellipse_arc_parameter`), pour expliquer « le paramètre est l'angle aux nœuds ».
  4. Les cinq primitives avec leurs lignes iso-u et iso-v et leur repère (`tests_primitives.cpp`, fonction `surfaces()`).
  5. Décalage 2D variable d'un profil (`img/offset2d.png`, `img/foil_offset.png`) et repli d'un décalage de surface (paraboloïde du test « fold », d = 1).
  6. Courbes sur surface (`img/curves_on_surface.png`, test « curve_on_surface »).
  7. Surface de révolution : méridienne 2D, axe, repère (test « surface_of_revolution », quatre poses).
  8. Rangement des pôles d'une surface (U le plus rapide), `polesU(j)` et `polesV(i)`, `isoU` et `isoV` (test « isoUV »).
  9. Effet de `trim(u1, u2, true)` contre `trim(u1, u2, false)` sur les nœuds et les bornes, avec `smooth_spans`.

## Thème C : Construction, interpolation, approximation, outils et mise en forme

Périmètre : les en-têtes qui fabriquent ou modifient des courbes et surfaces B-spline à partir de points, de contraintes ou d'autres courbes (constructions directes, interpolation, moindres carrés, loft, Gordon, surface à n côtés, repères mobiles, jonction, prolongement, déformation locale). Tout est dans le namespace `gbs`, gabarits sur `T` (flottant) et `dim`. Le noyau BREP n'est cité que comme appelant.

Convention des colonnes « Tests C++ » : les tests sont écrits `TEST(suite, nom)` (macro doctest de compatibilité, `tests/doctest_gtest.hpp`), notés ici `fichier` : « nom ».

---

### Constructions directes de courbes (`gbs/bscbuild.h`, 169 l., `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `build_segment(p1, p2, normalized_param=false)` : segment de degré 1, paramètre de 0 à la longueur (ou 0 à 1) | `bscbuild.h:23` | — | `tests_bscbuild.cpp` : « build_lenght » (indirect), `tests_curves_shapping.cpp` (tracé) | `test_BSCurve.py::test_compute_rolling_ball`, `test_elementary.py` | `gbs.build_segment1d/2d/3d` | — |
| `build_ellipse(r1, r2, center)` : ellipse complète rationnelle, degré 2, 9 pôles, nœuds aux quarts, dans le plan xy | `bscbuild.h:43` | NURBS à 9 pôles du cercle (déduit, non cité dans le code) | `tests_bscbuild.cpp` : « build_elipse » | — | `gbs.build_ellipse1d/2d/3d` | — |
| `build_circle(r, center)` : `build_ellipse(r, r, center)` | `bscbuild.h:102` | idem | `tests_bscbuild.cpp` : « build_circle » | `test_BSCurve.py::test_arc_length_distrib_params` | `gbs.build_circle1d/2d/3d` | — |
| `build_derivate(crv)` : courbe dérivée d'une `BSCurve` non rationnelle (degré p − 1) | `bscbuild.h:117` | hodographe, NURBS Book A3.3 cité par News v0.5.0 pour `derivative_curve` (autre fonction) ; ici (déduit, non cité dans le code) | `tests_bscbuild.cpp` : « build_derivate » | — | `gbs.build_derivate` (1d, 2d, 3d) | — |
| `build_integrate(crv, P0)` : primitive d'une `BSCurve` non rationnelle depuis `P0` (degré p + 1) | `bscbuild.h:153` | — | `tests_bscbuild.cpp` : « build_integrate » | — | `gbs.build_integrate` | — |

### Loft, Gordon (`gbs/bssbuild.h`, 753 l. ; `gbs/loft/loftBase.h`, 239 l. ; `loftGeneric.h`, 173 l. ; `loftCurves.h`, 201 l. ; `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `loft(range, q_max = 3)` et `loft(range, v, q)` : surface passant par une suite de `BSCurve` ou `BSCurveRational` (vector, list, liste d'initialisation) ; rend `BSSurface` ou `BSSurfaceRational` selon le type des courbes | `loftCurves.h:57, 75, 86, 97` | NURBS Book § 10.3 (skinning), paramètres v par corde moyennée Éq. 10.8 (`loftBase.h:173-190, 224-226`) ; `bench/NURBS_AUDIT.md` l. 134 : « unify → V par Éq. 9.8 → A9.1 par colonne » | `tests_bssbuild.cpp` : « loft », « loft_u », « loft1d », « loft2d_sharp », « loft2d_sharp_partial », « loft_rational », « loft_averaged_chord_param_71 », « loft_overspecified_degree_clamps_consistently » | `test_BSSurface.py::test_loft` (sans assertion), `test_json.py` (`loftbs`) | `gbs.loftbs(bs_lst, v_degree_max)`, `gbs.loftbs(bs_lst, v, v_degree)`, `gbs.loftbs(bs_lst, v, flat_v, v_degree)` : `BSCurve` non rationnelles seulement, pas de valeur par défaut de `v_degree_max` | News v0.5.0 (#71, #40) |
| `loft(vector<shared_ptr<Curve>>, v_degree_max, dev, np, deg_approx)` et variante `(…, v, q, …)` : chaque courbe est d'abord convertie par `to_bs_curve` (approximation si elle n'est pas une `BSCurve`) | `loftCurves.h:119, 149` | § 10.3 | — (aucun test C++ direct trouvé) | `test_BSSurface.py::test_loft` | `gbs.loft(crv_lst, v_degree_max=3, dev=0.01, np=100, deg_approx=5)`, `gbs.loft(crv_lst, v, q, …)` en 1d, 2d, 3d | — |
| `loft_generic(first, last, …)` (6 surcharges : itérateurs ou conteneur ; `(v, flat_v, q)`, `(v, q)`, `(q_max)`) : cœur commun, borne q à n_sections − 1 | `loftGeneric.h:25, 64, 85, 121, 141, 170` | § 10.3 | « loft_rational_flat_v_returns_surface », « loft_overspecified_degree_clamps_consistently », « loft_algo », « loft2 » | via `loftbs` | via `gbs.loftbs` | — |
| `loft(curves_info, …)` (3 surcharges sur `BSCurveInfo`) : unifie degré et nœuds, résout les pôles ; rend des tuples (pôles, nœuds, degrés) | `loftBase.h:112, 162, 222` | § 10.3 | « loft_algo », « loft2 » | — | — | — |
| `loft_averaged_params(curves_info, mode)` : paramètres v par corde moyennée sur les rangées de pôles, rangées dégénérées ignorées, repli uniforme | `loftBase.h:192` | NURBS Book § 10.3, Éq. 10.8 (`loftBase.h:173-175`) | « loft_averaged_chord_param_71 » | — | — | News v0.5.0 |
| `build_loft_surface_poles_core<T, dim, nc>(B, flat_v, v, q)` : système en v factorisé une fois (LU à pivot partiel), toutes les colonnes résolues ensemble ; `nc = 1` positions, `nc = 2` positions + tangentes | `loftBase.h:29` | — | « loft_with_spine_imposed_v_checks » (refus du système singulier) | — | — | News l. 56 |
| `build_loft_surface_poles(poles_curves, flat_v, v, flat_u, p, q)` : enveloppe `nc = 1` (`flat_u` et `p` inutilisés, gardés pour l'API) | `loftBase.h:71` | — | « loft_algo » | — | — | — |
| `loft_pieces(pieces, v, q = 3, tol)` : contours découpés en morceaux, chaque morceau lofté seul aux mêmes `v` ; les morceaux consécutifs partagent exactement leur frontière | `loftCurves.h:177` | NURBS Book § 10.3 (`loftCurves.h:163`) | hors fichiers du thème : `tests_brep_shell.cpp` (fichier BREP, l. 56 et suivantes) | hors fichiers du thème : `test_brep_shell.py` (l. 24, 50-57) | `gbs.loft_pieces(pieces, v, q=3, tol=1e-6)` (non rationnel et rationnel, 1d à 3d) | News l. 45 |
| `loft(bs_lst, spine, v_degree_max = 3)` : loft guidé par une épine (liste de pointeurs `BSCurveGeneral*` ou de `BSCurve`) ; position et tangente de l'épine imposées à chaque section (Hermite en v), pied de chaque section par `extrema_curve_curve` | `bssbuild.h:341, 368` (cœur `detail::loft_spine` `:249`) | nœuds v moyennés sur les sites doublés, NURBS Book 9.8 (`bssbuild.h:297-301`) | « loft_with_spine » (aucune assertion, « TODO: Fix shape » `tests_bssbuild.cpp:305`), « loft_rational_with_spine », « loft_overspecified_degree_clamps_consistently » | — | — | News l. 56, v0.5.0 (#58) |
| `loft(bs_lst, spine, v, v_degree_max = 3)` : idem aux paramètres `v` imposés (paramètres de l'épine) ; chaque colonne de pôles interpolée seule | `bssbuild.h:361, 375` | idem | « loft_with_spine_imposed_v », « loft_with_spine_imposed_v_checks » | — | — | News l. 46 |
| `loft_approx(bs_lst, spine, …)` (4 surcharges : `(ku, p, q, n_poles_v, n_u)`, `(p, q, n_poles_u, n_poles_v, n_u)`, `(v_degree_max = 3)`, liste de `BSCurve`) : loft par moindres carrés, l'épine ne fixe que les stations en v ; ajustement en coordonnées homogènes | `bssbuild.h:473, 501, 529, 557` | moindres carrés tensoriels (`approx` de `bssapprox.h`) ; issue #63 citée | « loft_rational_with_spine_approx » (tolérance d'ajustement annoncée 1e-3), « loft_non_rational_with_spine_approx » | — | — | News v0.5.0 (#63), l. 57 |
| `gordon(first_u, last_u, first_v, last_v, tol = extrema_tol)` : surface de Gordon d'un réseau de courbes, somme booléenne `Lu + Lv − Tuv` ; rend `BSSurface` | `bssbuild.h:669` | NURBS Book § 10.5.1 (cité dans `bench/NURBS_AUDIT.md` l. 136, pas dans le code) | « gordon_bss », « gordon_foils », « gordon_prop » | `test_BSSurface.py::test_gordon`, `test_json.py` | `gbs.gordonbs(u_crv_lst, v_crv_lst, tol=1e-6)` (1d, 2d, 3d ; `BSCurve` non rationnelles) | News 08 mar 2022 |
| `build_intersections(first, last, crv, tol)` et `(first_u, last_u, first_v, last_v, tol)` : paramètres et points de croisement du réseau, refus si une distance dépasse `tol` | `bssbuild.h:592, 635` | — | via les tests Gordon | via `test_gordon` | — | News l. 131 |
| Aides publiques : `get_BSCurves_ptr_cpy`, `get_v_columns`, `get_v_aligned_poles`, `get_max_degree`, `spine_tangent_to_pole`, `get_tg_from_spine_at`, `get_tg_from_spine` | `bssbuild.h:34, 49, 71, 104, 140, 166, 228` | — | indirects | — | — | — |

### Surface à n côtés (`gbs/nsided.h`, 630 l., `gbs` ; internes dans `gbs::nsided_detail`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `Ribbon<T>` : un côté du trou, courbe `curve` sur `[t0, t1]` et direction transverse `cross` (courbes 3D en `shared_ptr`) | `nsided.h:91` | rubans : Salvi, Várady, Rockwood 2014 (`brep6_pr02_nsided.md` § 2) | `tests_nsided.cpp` (tous) | `test_nsided.py::test_ribbon_interval_by_default` | `gbs.Ribbon(curve, cross, t0=0, t1=1)` | `brep6_pr02_nsided.md` § 3 |
| `GuideSphere<T>` : sphère vers laquelle la surface penche à l'intérieur (centre, rayon, poids) | `nsided.h:100` | — | « guide_sphere » | `test_guide_sphere`, `test_guide_sphere_option` | `gbs.GuideSphere(centre, radius, weight)` (champs en lecture seule) | News l. 13 |
| `NSidedOptions<T>` : `approx_tol` 1e-5, `angular_tol` 1e-5, `max_spans` 64, `side_weight` 1e5, `cross_weight` 1e3, `shape_tol` 0 (= 2e-3 de la taille, 10 `approx_tol` au moins), `side_samples` 0, `sphere` | `nsided.h:108` | — | « refusals », « tolerances_not_reached », « scale » | `test_refusals` | `gbs.NSidedOptions` | § 3 |
| `NSidedSurface<T>` : `surface` (B-spline bicubique sur [−1, 1]²), `polygon` (polygone régulier du domaine), `deviation`, `angle`, `spans` | `nsided.h:124` | — | tous | `test_octant` | `gbs.NSidedSurface` (lecture seule) | § 3 |
| `fill_n_sided(ribbons, options)` : surface d'énergie de flexion minimale sous les contraintes des côtés (positions, normales, dérivées transverses), par moindres carrés pondérés ; les carreaux sont doublés de 4 à `max_spans` | `nsided.h:514` | énergie de flexion (plaque mince) par moindres carrés ; règle de Dunavant à 6 points de degré 4 (`nsided.h:432-447`) ; compatibilité des coins : Gregory, Charrot 1984 ; Kato 1991 essayée et écartée (`nsided.h:33-34`, note § 2 et § 4.1) | « plane », « paraboloid_and_saddle », « sphere », « rotation_of_the_sides », « length_of_the_cross_directions », « refusals », « tolerances_not_reached », « scale », « guide_sphere » | `test_nsided.py::test_octant`, `test_guide_sphere`, `test_refusals` | `gbs.fill_n_sided(ribbons, options=NSidedOptions())`, `double` et 3D seulement, GIL relâché | `brep6_pr02_nsided.md` ; News l. 13, 14, 26 |

Appelant BREP : `gbs-brep/blend.h` (raccords de sommet).

### Repères mobiles (`gbs/movingframe.h`, 322 l., `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `enum class FrameLaw { RotationMinimizing, Frenet, FixedBinormal }` | `movingframe.h:53` | — | `tests_movingframe.cpp` | — | — | News l. 6 |
| `MovingFrame<T>(c, u1, u2, law, angle_tol = 1e-8, breaks = {}, closed = false, binormal = {})` : repère (o, x, y, z) le long d'une courbe 3D, z la tangente unitaire | `movingframe.h:61, 199` | rotation minimale : double réflexion de Wang, Jüttler, Zheng, Liu, ACM TOG 27(1), 2008 (`movingframe.h:10-15`) ; Frenet ; binormale fixe | « rotation_minimizing_on_a_helix », « rotation_minimizing_on_a_planar_curve », « closed_path », « breaks_and_accuracy », « refusals », « reversals_between_samples », « derivatives_and_accuracy » | — | — (non exposé ; atteint par `gbs.brep.make_pipe`) | News l. 6 |
| `operator()(u)` : `Frame3<T>` en `u` (borné à `[u1, u2]`) ; `law()`, `bounds()`, `closure_angle()` | `movingframe.h:279-285` | idem | idem | — | — | — |

Appelant BREP : `gbs-brep/pipe.h`.

### Interpolation de courbes (`gbs/bscinterp.h`, 883 l., `gbs` ; `gbs::collocation_detail`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| Types : `constrType<T, dim, nc>` (point puis nc − 1 dérivées), `constrPoint<T, dim>` (`v`, `u`, `d`), `bsc_constraint<T, dim>` = `(u, valeur, ordre)`, `bsc_bound<T, dim>` = `(u, point)` | `bscinterp.h:29, 32, 800, 802` | — | — | — | `gbs.constrPoint1d/2d/3d(pt, u, d)` ; les autres sont des listes ou tuples Python | — |
| `interpolate(Q, u, p)` et `interpolate(Q, p, mode)` (points ou `constrType<…, 1>`) : courbe de degré p par n points, nœuds moyennés | `bscinterp.h:745, 753, 762, 784` | « Nurbs book p365 » (`bscinterp.h:743`) : interpolation globale ; `bench/NURBS_AUDIT.md` : A9.1 | `tests_bsinterp.cpp` : « interp1 », « large_point_interpolation_banded », « interpolation_argument_guards », « interp_singular_collocation_throws » | `test_BSCinterp.py::test_cn`, `test_interpolate_cn_degree_not_below_points`, `test_interpolate_cn_parameters_checked`, `test_interpolate_cn_coincident_points` | `gbs.interpolate_cn(pts, p, mode=CHORD_LENGTH)`, `gbs.interpolate_cn(pts, u, p)`, `gbs.interpolate_cn(Q, p, mode)` (1d, 2d, 3d) | News l. 28, v0.5.0 (#34, #96) |
| `interpolate(vector<T> Q, u, p)` : fonction scalaire `BSCfunction<T>` | `bscinterp.h:792` | idem | « interpolation_argument_guards » | `test_BSCFunction.py`, `test_interpolate_cn_parameters_checked` | `gbs.interpolate_cn(Q, u, p)` | — |
| `interpolate(vector<points_vector>, p, mode)` : lot de N courbes indépendantes, en parallèle au-delà de `parallel_batch_min_size` | `bscinterp.h:776` | — | `tests_batch_build.cpp` : « batch_interpolate_bit_identical », « batch_interpolate_propagates_exception » | — | — | News v0.5.0 (#91) |
| `interpolate(Q, u, add_computed = false)` et `interpolate(Q, mode, add_computed)` avec `constrType<…, nc>` : interpolation d'Hermite par morceaux, degré 2 nc − 1 (2 nc + 1 avec `add_computed` : une dérivée de plus, calculée par Bessel, nulle aux extrémités) | `bscinterp.h:663, 719` | Bessel, « Nurbs book p 386 » (`bscinterp.h:136`) | « interp_C1 », « interp_C1_to_C2 », « interp_C2 », « hermite_band_path_value_and_derivatives », « interpolation_argument_guards » | `test_c1_2d`, `test_knots_and_hermite_checked` | `gbs.interpolate_c1(pts ou Q, mode ou u)`, `gbs.interpolate_c2(Q, mode ou u)` (voir Points d'attention pour la correspondance nc / add_computed) | News l. 28 |
| `interpolate(pt_begin, pt_end, cstr_lst, p)` : interpolation la plus générale, deux points d'extrémité et une liste de contraintes (valeur ou dérivée d'ordre quelconque) | `bscinterp.h:816` | NURBS Book A9.1 (`bench/NURBS_AUDIT.md` l. 121) | « multi_constrained_general », « interpolation_argument_guards », « interp_singular_collocation_throws » | `test_constrained_2d`, `test_json.py` | `gbs.interpolate(pt_begin, pt_end, cstr_lst, p)` | — |
| `build_poles(…)` (4 surcharges : `constrType` + nœuds + u ; lot de colonnes ; `constrPoint` ; points) : pôles pour des nœuds donnés | `bscinterp.h:452, 491, 529, 596` | LU bande sans pivot, stable car matrice totalement positive (Schoenberg-Whitney, de Boor ; `bscinterp.h:244-254`) ; repli LU creuse ou dense | « multi_constrained », « perf_build_poles_unif_constr », « scattered_constr_points_sparse_path », « unordered_constr_points_band_path » ; `tests_foils.cpp` | — | `gbs.build_poles(Q, k_flat, d)`, `gbs.build_poles(Q, k_flat, u, d)` (nc = 1, 2, 3), `gbs.build_poles(pts, k_flat, u, d)` | `bench/INTERP_AUDIT.md`, `COMPARE_AUDIT.md` |
| `build_3pt_tg_vec(pts, u)`, `build_3pt_tg_dir(pts, u)` : tangentes par trois points (vecteurs, ou directions unitaires) | `bscinterp.h:134, 164` | méthode de Bessel, NURBS Book p. 386 (`bscinterp.h:136, 170`) | « build_3pt_tg », « interpolation_argument_guards » | — | `gbs.build_3pt_tg_vec(pts, u)` ; `build_3pt_tg_dir` : — | — |
| `check_parameters(n, u)`, `parameters_of_points(pts, mode, adim)`, `check_interpolation_data(n, u, p)` : contrôles des données | `bscinterp.h:624, 644, 736` | — | « interpolation_argument_guards » | `test_interpolate_cn_parameters_checked`, `test_interpolate_cn_coincident_points` | — | News l. 28 |
| `solve_collocation(N, B)`, `assemble_collocation_sparse`, `band_lu<T>`, `collocation_solver<T>`, `get_constrain` : solveurs et aides (publics mais internes d'usage) | `bscinterp.h:114, 210, 256, 415, 604` | voir `build_poles` | « interp_singular_collocation_throws » | — | — | — |
| `clamp_poles(BSCurve<T,2>, bounds)` : pôles d'une pcourbe ramenés dans un rectangle | `bscinterp.h:876` | — | — (aucun dans les tests du thème) | — | — | News l. 138 |

Appelants hors thème (grep rapide) : `gbs-brep/blend.h`, `gbs-brep/pcurve.h` et `gbs/intersect/marching.h` (`clamp_poles`), `gbs-mesh/tfi.h`, `gbs-mesh/mshedge.h`, `gbs-io/fromjson.h`, `gbs/bscanalysis.h`.

### Interpolation de surfaces (`gbs/bssinterp.h`, 369 l., `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `bss_constraint<T, dim>` = `(u, v, valeur, du, dv)` | `bssinterp.h:10` | — | — | `test_shaping.py` | tuple Python | — |
| `interpolate(Q, n_poles_v, p, q, mode)` : surface par une grille de points (U d'abord), paramètres moyennés par rangées puis ramenés à [0, 1] | `bssinterp.h:185` | NURBS Book A9.4 (`bench/NURBS_AUDIT.md` l. 123) ; système séparable `Mu P Mvᵀ = Q` (`bssinterp.h:143-149`) | `tests_bsinterp.cpp` : « interpolation_argument_guards » ; `tests_bssurf.cpp:748` « grid_interp_separable_matches_dense » (fichier d'un autre thème, non lu) | `test_BSCinterp.py::test_interpolate_cn_surface_degree_not_below_points` | `gbs.interpolate_cn(Q, n_poles_v, p, q, mode=CHORD_LENGTH)` (1d, 2d, 3d) | News l. 28, v0.5.0 (#34) |
| `build_poles(Q, ku, kv, u, v, p, q)` : pôles d'une grille pour des nœuds et paramètres donnés | `bssinterp.h:131` | A9.4 | « interp_singular_collocation_throws » ; `tests_bssbuild.cpp` « gordon_foils » | notebook `gordon.ipynb` | `gbs.build_poles(Q, k_flat_u, k_flat_v, u, v, p, q)` | — |
| `interpolate(Q, n_polesv, p, q, bounds = {0,1,0,1}, mults = {1,1})` avec `bss_constraint` : surface sous contraintes dispersées (valeurs et dérivées), nœuds uniformes de multiplicité `mults` | `bssinterp.h:331` | « A9.4′ » (`bench/NURBS_AUDIT.md` l. 124) | « interpolation_argument_guards » | — | — | News 08 mar 2022 |
| `build_poles(Q, ku, kv, p, q)` avec `bss_constraint` : « Internal use… Use it at your own risks! » (`bssinterp.h:238-242`) | `bssinterp.h:254` | idem | — | — | `gbs.build_poles(Q, k_flat_u, k_flat_v, p, q)` | — |
| Aides : `get_constraints_bounds`, `extract_U`, `extract_V`, `fill_poles_matrix`, `build_poles(N_inv, Q)` | `bssinterp.h:13, 23, 35, 51, 106` | — | `tests_bssurf.cpp:713` « fill_poles_matrix_banded_matches_recursive_A2 » (fichier d'un autre thème, non lu) | — | — | — |

### Approximation de courbes (`gbs/bscapprox.h`, 513 l., `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `approx(pts, p, n_poles, u, k_flat)` : moindres carrés libres, nœuds donnés | `bscapprox.h:134` | NURBS Book A9.6, Éq. 9.63 à 9.67, équations normales `NᵀN P = NᵀQ` (`bscapprox.h:16-21`) | `tests_bscapprox.cpp` : « approx_plain_structured_matches_dense_qr_A3 », « approx_rejects_illposed_pole_counts_C3 » | — | — | `bench/APPROX_AUDIT.md` |
| `approx_bound_fixed(pts, p, n_poles, u, k_flat)` : idem, premier et dernier pôle fixés aux points d'extrémité | `bscapprox.h:79` | Éq. 9.63 (`APPROX_AUDIT.md` B2) | « approx_bound_fixed_banded_matches_recursive_A1 », « approx_rejects_illposed_pole_counts_C3 » | — | `gbs.approx_bound_fixed(pts, p, n_poles, u, k_flat)` | — |
| `approx(pts, p, n_poles, u, fix_bound)` : nœuds uniformes construits sur `[u.front(), u.back()]` | `bscapprox.h:172` | idem | « approx_simple », « approx_simple_nurbs », « approx_rejects_illposed_pole_counts_C3 » | — | `gbs.approx(pts, p, n_poles, u, fix_bound=True)` | News l. 57 |
| `approx(pts, p, n_poles, mode, adimensionnal = false)` : paramètres calculés, extrémités fixées | `bscapprox.h:308` | idem | « approx_simple » | bench `compare_build.py` | `gbs.approx(pts, deg, n_poles, mode=CHORD_LENGTH, adimensionnal=False)` | — |
| `refine_approx(pts, u, crv, fix_bound, d_max, d_avg, n_max)` : insère un nœud par passe au pire point situé bien à l'intérieur d'un intervalle, jusqu'aux écarts max et moyen | `bscapprox.h:191` | — (heuristique propre) | « refine_approx_honors_average_tolerance_C1 », « refine_approx_honors_max_tolerance_near_knots_C2 », « approx_refined », « approx_refined_nurbs » | — | — (binding commenté, `gbsbindapprox.h:54-72`) | News v0.5.0 (#65) |
| `approx(pts, u, p, fix_bound, d_max, d_avg, n_max)` et `approx(pts, p, mode, fix_bound, d_max, d_avg, n_max, adimensionnal)` : départ à 2 p pôles puis `refine_approx` | `bscapprox.h:270, 289` | idem | « approx_refined » | notebook `foils_param.ipynb` | `gbs.approx(pts, u, p, fix_bound=True, d_max=1e-3, d_avg=1e-4, n_max=200)`, `gbs.approx(pts, deg, mode=CHORD_LENGTH, fix_bound=True, d_max=1e-3, d_avg=1e-4, n_max=200, adimensionnal=False)` | — |
| `approx(vector<points>, p, n_poles, mode, adim)` : lot de N approximations indépendantes | `bscapprox.h:321` | — | `tests_batch_build.cpp` : « batch_approx_bit_identical » | — | — | #91 |
| `approx(const Curve &, …)` (7 surcharges : `(deviation, p, mode, np)`, `(deviation, n_poles, p, mode)`, `(p, n_poles, k_flat, deviation, np, n_max_pts)`, `(deviation, tol, p, np)`, `(deviation, tol, p, n_poles, np)`, `(u1, u2, deviation, tol, p, np)`, `(trf_func, deviation, tol, p, np)`, `(p, np)`) : approximation d'une courbe quelconque, échantillonnée par déviation ou uniformément | `bscapprox.h:363, 382, 408, 428, 446, 466, 475, 506` | idem | « approx_curve », « curve_approx_overloads_smoke_PR4 » | — | `gbs.approx(crv, deviation, tol, p, bp=30)`, `gbs.approx(crv, trf_func, deviation, tol, p, bp=30)`, `gbs.approx(crv, deviation, tol, p, n_poles, bp=30)`, `gbs.approx(crv, u1, u2, deviation, tol, p, bp=30)`, `gbs.approx(crv, p, np)` ; les trois premières surcharges C++ : — | — |
| `solve_approx_banded`, `check_approx_sizes`, `default_n_poles`, `sample_by_deviation`, `refine_from_points` : aides | `bscapprox.h:23, 46, 65, 331, 343` | Cholesky (LDLT) dense sous 100 points, `SimplicialLDLT` creux au-delà (`bscapprox.h:26-35`) | « approx_rejects_illposed_pole_counts_C3 » | — | — | — |

Binding voisin (hors en-têtes du thème) : `gbs.bscurve1d/2d/3d_approx_from_points(fname, p, mode, n_skip_line, split_char)` de `gbs-io/fromtext.h` (`gbsbindapprox.h:234`), utilisé par les notebooks. Appelants hors thème : `gbs/offsets.h`, `gbs-io/fromtext.h`, `gbs-io/iges.h`.

### Approximation de surfaces (`gbs/bssapprox.h`, 157 l., `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `approx(Q, ku, kv, u, v, p, q)` : moindres carrés sur une grille de points ; rend le vecteur de pôles (pas une surface) | `bssapprox.h:36` | Éq. 9.63 à 9.67 en produit tensoriel, équations normales séparables `Cu P Cv = Muᵀ Q Mv` (`bssapprox.h:46-53`, `NURBS_AUDIT.md` l. 127) | `tests_approx.cpp` : « surf_on_grid » (1 assertion), « surf_approx_rejects_illposed_pole_counts_C3 », « surf_grid_separable_matches_dense_qr_A3 » | — | — | `APPROX_AUDIT.md` |
| `approx(Q, ku, kv, p, q)` avec `bss_constraint` : moindres carrés sous contraintes dispersées (valeurs, dérivées) ; rend `BSSurface` ; QR dense à pivot de colonnes | `bssapprox.h:89` | — | — (aucun test direct trouvé dans les fichiers lus) | — | `gbs.approx(constraints, k_flaut_u, k_flaut_v, p, q)` (1d, 2d, 3d) | News 08 mar 2022 |
| `check_approx_sizes_surf(n_poles_u, p, n_poles_v, q, n_constraints)` | `bssapprox.h:17` | — | « surf_approx_rejects_illposed_pole_counts_C3 » | — | — | — |

### Outils de courbes (`gbs/bsctools.h`, 1063 l., `gbs` ; `gbs::bsc_detail`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `blossom(poles, knots, degree, span, t)` (4 surcharges : pôles ou courbe, `std::span` ou liste) : forme polaire du polynôme d'un intervalle de nœuds ; homogène pour une courbe rationnelle | `bsctools.h:41, 75, 87, 95` | algorithme de de Boor avec une valeur par niveau (Ramshaw) (`bsctools.h:28`) | `tests_bsctools.cpp` : « blossom » | `test_BSCurveTools.py::test_blossom` | `gbs.blossom(poles, knots, degree, span, t)` (pôles de 1 à 4 coordonnées), `gbs.blossom(crv, span, t)` | News l. 38 |
| `extrapolated(crv, {dt0, dt1})` : courbe prolongée au-delà de ses extrémités par le même polynôme, sans nœud inséré ; inchangée entre ses bornes | `bsctools.h:143` | blossom aux nœuds déplacés (`bsctools.h:133-137`) | « extrapolated » | — | — (seul `extrapolated_v` des surfaces est exposé) | — |
| `has_nurbs(list<Curve*>)` : une courbe rationnelle dans la liste ? | `bsctools.h:175` | — | `tests_bssbuild.cpp` : « has_nurbs » | — | — | — |
| `to_bs_curve(shared_ptr<Curve>, dev, np, deg_approx, mode)` : copie si `BSCurve`, sinon approximation | `bsctools.h:204` | — | — | via `gbs.loft` | — | — |
| `check_curve(crv)` | `bsctools.h:220` | — | — | — | — | — |
| `get_bs_curves_info(first, last)` : `BSCurveInfo` (pôles, nœuds plats, degré) d'une suite de courbes ou de pointeurs partagés | `bsctools.h:240` | — | indirect (loft) | — | — | — |
| `unify_degree(curves_info)`, `unify_knots(curves_info)` (et la forme à 5 arguments) : degré le plus haut, bornes de la première courbe, nœuds communs | `bsctools.h:292, 332, 379` | élévation de degré et insertion de nœuds ; « A5.3 ≡ A5.1 répété » (`NURBS_AUDIT.md` l. 106) | « unify_curves » ; `tests_bssbuild.cpp` « loft_algo » | — | — | News l. 23 |
| `unify_curves(container)` : unifie degré et nœuds d'un conteneur de `BSCurve` ou `BSCurveRational`, en place | `bsctools.h:456` | idem | « unify_curves » | — | — | News l. 23 |
| Dépréciées : `unify_curves_degree`, `unify_knots(pk1, pk2, degree)` (« Suspicious, I guess it contains error », `bsctools.h:475`), `unify_curves_knots` (2 formes), `unified_curves` | `bsctools.h:470, 479, 511, 526, 534` | — | — | — | — | News l. 23 |
| `join(crv1, crv2)` (références ou pointeurs) : deux courbes bout à bout en une, géométrie conservée, pôle commun = moyenne, nœuds de la seconde décalés | `bsctools.h:557, 616` | — | « join » ; `tests_bssjoin.cpp` « curves » | `test_BSCurveTools.py::test_join` | `gbs.join(crv1, crv2)` : deux courbes de même nature seulement (toutes deux rationnelles ou non), 1d à 3d | News l. 40 |
| `c2_connect(crv1, crv2)` : raccord de la fin de crv1 au début de crv2, point + dérivées 1 et 2 (Hermite, degré 5) | `bsctools.h:625` | — | — (aucun test direct trouvé) | — | — | News 30 nov 2020 |
| `c2_connect(crv1, crv2, t1, t2)` : idem avec dérivées troisièmes pondérées (degré 7) | `bsctools.h:661` | — | — | — | — | — |
| `c2_connect(p1, p2, t1, t2, c1, c2, e)` (2D), `c2_connect(Curve<T,2>, Curve<T,2>, e)`, `c2_connect(crv1, crv2, u1, u2, side1, side2, e)` : raccord 2D « imitant une ellipse », degré 4, `e` règle la courbure au milieu | `bsctools.h:677, 740, 757` | — | « c2_connect_2d » | — | — | — |
| `c2_connect<T, dim>(crv1, crv2, e)` : raccord cubique passant par un point milieu décalé de `e` | `bsctools.h:778` | — | — | — | — | — |
| `cn_connect(crv1, crv2, du, p, n)` : raccord interpolant les n premières dérivées aux deux bouts, paramètre de 0 à `du` | `bsctools.h:639` | — | « cn_connect » | — | — (le notebook `continuity.ipynb` le refait avec `gbs.interpolate`) | News 11 apr 2021 |
| `c3_connect(crv1, crv2)` : point + trois dérivées aux deux bouts (degré 7) | `bsctools.h:812` | — | « c3_connect_2d » | — (utilisé par `docs/sources/examples/gbs_examples.py:562`) | `gbs.c3_connect(crv1, crv2)` (non rationnel, 1d à 3d) | — |
| `c3_connect(crv1, crv2, e)` : variante « ellipse » ; gabarit sur `dim` mais type de retour `BSCurve<T, 2>` | `bsctools.h:836` | — | « c3_connect_2d » | — | — | — |
| `add_dimension(crv, val = 0)` : copie avec une coordonnée de plus (le poids reste en dernier) | `bsctools.h:904` | — | « add_dimension_rational » | `test_BSCurve.py::test_to_3d` | `gbs.to_bscurve_3d(crv2d, z=0)` (non rationnel 2D → 3D seulement, `gbsbind.cpp:369`) | — |
| `extention_to_point(crv, pt, u, u_new, natural_end, max_cont)` et `(crv, pt, u, natural_end, max_cont)` : courbe de prolongement de `crv(u)` vers `pt` | `bsctools.h:937, 971` | interpolation générale | « extend_to_point », « extend_to_point_rational » | — | `gbs.extention_to_point(crv, pt, u, natural_end, max_cont=None)` (déclaré deux fois avec la même signature ; la forme à `u_new` : —) | News 22 may 2021 |
| `extended_to_point(crv, pt, natural_end, max_cont)` et `(crv, pt, at_end, natural_end, max_cont)` : courbe prolongée jusqu'à `pt` puis jointe | `bsctools.h:992, 1011` | — | « extend_to_point » | — | `gbs.extended_to_point(crv, pt, at_end, natural_end, max_cont=None)` | — |
| `extended(crv, l, at_end, relative, natural_end, max_cont)` : prolongée d'une longueur (absolue ou relative) le long de la tangente | `bsctools.h:1040` | — | « extend_to_point » | — | `gbs.extended(crv, l, at_end, relative, natural_end, max_cont=None)` | — |

Appelants BREP : `gbs-brep/fillet.h` (`unify_curves`, `extrapolated`), `gbs-brep/thick.h` (`extrapolated`).

### Outils de surfaces (`gbs/bsstools.h`, 633 l., `gbs` ; `gbs::bss_detail`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `unify_knots(surfaces_info)` (et forme à 5 arguments sur un jeu de rangées) : nœuds communs en u et v d'un ensemble de `BSSurfaceInfo`, bornes de la première | `bsstools.h:19, 40` | insertion de nœuds | `tests_bssurftools.cpp` : « unify » | — | — | — |
| `add_dimension(srf, val = 0)` | `bsstools.h:103` | — | « add_dimension_rational » | — | `gbs.add_dimension(srf, val=0)` (1d à 3d, rationnel ou non), `gbs.to_bssurface_3d(srf2d, z=0)` | — |
| `extention_to_curve(srf, crv, natural_end, max_cont)` : bande prolongeant `srf` depuis u_max jusqu'à une courbe | `bsstools.h:132` | — | « extention » (aucune assertion) | — | `gbs.extention_to_curve(srf, crv, natural_end, max_cont=None)` | News 22 may 2021 |
| `join(srf1, srf2)` : colle srf2 après srf1 le long de u ; exige les mêmes nœuds en v | `bsstools.h:187` | — | « extention » (indirect, sans assertion) | — | `gbs.join(srf1, srf2)` (docstring : « in v direction ») | — |
| `split_u(srf, u)`, `split_v(srf, v)` : deux copies rognées | `bsstools.h:262, 287` | — | `tests_bssjoin.cpp` (préparation des cas) | `test_BSSurface.py::test_join_surfaces` | `gbs.split_u`, `gbs.split_v` | — |
| `extended_to_curve(srf, crv, natural_end, max_cont)` | `bsstools.h:306` | — | « extention » (sans assertion) | — | `gbs.extended_to_curve` | — |
| `extention(srf, l_ext, natural_end, max_cont)` et `(srf, l_ext, SurfaceBound, …)` : bande de prolongement de longueur `l_ext` au bord choisi | `bsstools.h:313, 347` | — | « extention » (sans assertion) | — | exposée sous le nom `gbs.extended(srf, l_ext, location, natural_end, max_cont=None)` (`gbsBindSurfaceTools.h:81-89`) | img `SurfaceExtension.png` |
| `extended(srf, l_ext, natural_end, max_cont)` et `(srf, l_ext, SurfaceBound, …)` : surface prolongée et jointe | `bsstools.h:338, 380` | — | — | — | — (le nom Python `extended` pointe sur `extention`) | — |
| `enum class SurfaceBound { U_START, U_END, V_START, V_END }` | `bsstools.h:344` | — | « extention » | — | `gbs.SurfaceBound` | — |
| `extrapolated_v(srf, {dv0, dv1})` : surface prolongée en v par le même polynôme, sans nœud inséré, colonne par colonne | `bsstools.h:490` | blossom (`bsstools.h:478-482`) | « extrapolated_v » | — (aucun dans les tests du thème) | `gbs.extrapolated_v(srf, dv)` (1d à 3d, rationnel ou non) | News l. 45 |
| `slowest_across_v(srf, v, n = 64)` : plus petite vitesse \|dS/dv\| le long d'une iso-v (échantillons puis section dorée) | `bsstools.h:527` | section dorée (`bsstools.h:424-461`) | « slowest_across_v » | — | `gbs.slowest_across_v(srf, v, n=64)` | News l. 45 |
| `extrapolated_v_by_lengths(surfaces, {l0, l1})` : plusieurs surfaces aux mêmes nœuds v prolongées ensemble d'au moins une longueur | `bsstools.h:615` | — | « extrapolated_v », « extrapolated_v_by_lengths_slowing » | hors fichiers du thème : `test_brep_shell.py` (l. 28, 55) | `gbs.extrapolated_v_by_lengths(surfaces, lengths)` | News l. 45 |

Appelant BREP : `gbs-brep/thick.h` (`extrapolated_v`).

### Mise en forme locale (`gbs/bscshaping.h`, 232 l. ; `gbs/bssshaping.h`, 236 l. ; `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `moved_to_point(crv, pt, u, fix_bounds = false)`, `move_to_point(crv, …)` : déplace les pôles influents pour que la courbe passe par `pt` en `u` | `bscshaping.h:195, 228` | solution de norme minimale `ΔP = Bᵀ (B Bᵀ)⁻¹ ΔX` (déduit, non cité dans le code ; proche de NURBS Book § 11.5) | `tests_curves_shapping.cpp` : « move_to_point » | `test_shaping.py::test_move_curve_point` | `gbs.moved_to_point(curve, pt, u, fix_bounds=False)`, `gbs.move_to_point(…)` (1d à 3d, `BSCurve` seulement) | — |
| `move_to_constraints_delta(poles, constraints_delta, k, p, i1, i2)`, `moved_to_constraints_delta(crv, constraints_delta, i1, i2)` : idem pour plusieurs écarts (valeurs ou dérivées) sur les pôles `i1..i2` | `bscshaping.h:21, 93` | idem ; moindres carrés si plus de contraintes que de pôles | « singular_constraints_throw » | — | `gbs.move_to_constraints_delta(poles, …)` (sans effet utile en Python : la liste de pôles est copiée), `gbs.moved_to_constraints_delta(crv, constraints_delta, i1, i2)` | — |
| `moved_to_constraints(crv, constraints, fix_bounds)`, `move_to_constraints(crv, …)` : contraintes absolues | `bscshaping.h:144, 159` | idem | — (aucun test) | — | `gbs.moved_to_constraints`, `gbs.move_to_constraints` | voir Limites (défaut) |
| `find_span_range(crv, constraints)`, `convert_constraints_to_delta(crv, constraints)`, `move_to_point_delta(…)` | `bscshaping.h:104, 122, 178` | — | indirect | — | `gbs.find_span_range`, `gbs.convert_constraints_to_delta` ; `move_to_point_delta` : — | — |
| Surfaces : `moved_to_point(srf, pt, u, v, fix_bounds)`, `move_to_point(srf, …)`, `moved_to_constraints(srf, constraints, fix_bounds)`, `moved_to_constraints_delta(srf, deltas, i1, i2, j1, j2)`, `move_to_constraints_delta(poles, …)`, `find_span_range(srf, …)`, `convert_constraints_to_delta(srf, …)` | `bssshaping.h:216, 226, 184, 116, 26, 133, 160` | idem | `tests_surfaces_shapping.cpp` : « move_to_point », « move_to_constraints » | `test_shaping.py::test_move_surf_point` | `gbs.moved_to_point(srf, pt, u, v, fix_bounds=False)`, `gbs.move_to_point(srf, …)`, `gbs.moved_to_constraints(srf, …)`, `gbs.moved_to_constraints_delta(srf, …)` ; `move_to_constraints_delta` sur pôles : commenté (`gbsBindShaping.h:119-143`) ; `find_span_range` et `convert_constraints_to_delta` de surface : — | — |

### Jonction lisse de B-splines (`gbs/bssjoin.h`, 510 l., `gbs` ; `gbs::bssjoin_detail`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `enum class SurfaceSide { u_min, u_max, v_min, v_max }` | `bssjoin.h:63` | — | `tests_bssjoin.cpp` | `test_BSSurface.py::test_join_surfaces` | `gbs.SurfaceSide` | `brep4_pr01ter_join_bsplines.md` § 2.1 |
| `SurfaceJoin<T, dim>` : `surface`, `map` (6 coefficients affines des paramètres de b), `knots_removed`, `deviation`, `side_a`, `side_b` | `bssjoin.h:73` | — | idem | idem | `gbs.SurfaceJoin3d` (3D seulement) | § 2.1 |
| `CurveJoin<T, dim>` : `curve`, `knots_removed`, `deviation` | `bssjoin.h:85` | — | « curves » | `test_join_curves` | `gbs.CurveJoin2d`, `gbs.CurveJoin3d` | — |
| `join_surfaces(a, b, tol)` et `join_surfaces(a, b, side_a, side_b, tol)` : deux surfaces non rationnelles partageant un côté réunies en une ; degrés et nœuds rendus communs le long du côté, vitesses transverses accordées, nœud de jonction retiré autant que `tol` le permet ; rend `std::optional` | `bssjoin.h:474, 485` | retrait de nœud NURBS Book A5.8 (`bssjoin.h:101-105`), élévation de degré et insertion exactes | « pieces_joined_back », « the_parameters_of_b_turned », « other_knots_degrees_and_speed », « a_kink_stays_a_knot », « sides_apart_or_close », « large_parameters », « not_clamped_refused », « collapsed_side_skipped », « smoothest_side_chosen », « deviation_within_tol » | `test_BSSurface.py::test_join_surfaces` | `gbs.join_surfaces(a, b, tol)`, `gbs.join_surfaces(a, b, side_a, side_b, tol)` ; `double`, 3D ; `None` si pas de jonction | note § 2.1 ; News l. 40 |
| `join_curves(a, b, tol)` : `join(a, b)` puis retrait du nœud de jonction dans `tol` | `bssjoin.h:496` | A5.8 | « curves », « not_clamped_refused » | `test_BSSurface.py::test_join_curves` | `gbs.join_curves(a, b, tol)` (2d, 3d) | News l. 40 |

Appelant BREP : `gbs-brep/unify.h` (`unify_faces`, `join_smooth_edges`).

---

### Concepts et invariants

- **Gabarits.** Tout est gabarit sur `T` et `dim`. `fill_n_sided`, `MovingFrame`, `join_surfaces`, `join_curves` exigent `std::floating_point T` ; `fill_n_sided` et `MovingFrame` sont fixés à la 3D (`nsided.h:93`, `movingframe.h:63`). Les bindings n'instancient que `double`, en 1d, 2d, 3d (`gbsbindinterp.cpp:21-27`, `gbsbindapprox.cpp:6-8`, `gbsBindCurveTools.cpp`, `gbsBindSurfaceTools.cpp:108-113`).
- **Nœuds.** Les fonctions prennent et rendent des vecteurs de nœuds plats (`k_flat`, `flat_u`, `flat_v`). L'interpolation de degré p utilise des nœuds moyennés sur les paramètres (`build_simple_mult_flat_knots(u, p)`, `bscinterp.h:748`) ; l'approximation à nombre de pôles donné utilise des nœuds uniformes sur `[u.front(), u.back()]` (`bscapprox.h:178`) ; l'Hermite par morceaux met une multiplicité `nc` aux nœuds intérieurs et p + 1 aux extrémités (`bscinterp.h:673-678`).
- **Paramétrisation.** `KnotsCalcMode` : `EQUALLY_SPACED`, `CHORD_LENGTH`, `CENTRIPETAL`. `interpolate(Q, p, mode)` ramène les paramètres à [0, 1] (`bscinterp.h:757`) ; l'Hermite `interpolate(Q, mode, …)` garde la longueur de corde (`bscinterp.h:725`) ; l'approximation garde la longueur de corde sauf `adimensionnal = true` (`bscapprox.h:291`). L'interpolation de surface sur grille moyenne les paramètres des rangées puis les ramène à [0, 1] (`bssinterp.h:220-233`).
- **Ordre des pôles et des points de surface.** U d'abord : indice `i + n_u * j` (`bssinterp.h:148-149`, `bssapprox.h:53`). Une grille de points suit le même ordre (`bssinterp.h:170`).
- **Pôles rationnels.** Coordonnées homogènes, poids en dernière composante. Le loft travaille sur les pôles homogènes (`loftBase.h:181-182`, `bssbuild.h:118-133`) ; `join` ramène à 1 le poids des pôles de jonction (`bsctools.h:583-587`) ; `blossom` et `extrapolated` opèrent en homogène (`bsctools.h:34-35, 137`) ; `add_dimension` insère la coordonnée avant le poids (`bsctools.h:914`).
- **Paramètres du loft.** Sans `v` donné : corde moyennée sur les rangées de pôles, dans [0, 1] (`loftBase.h:192-219`). Le degré en v est borné à n_sections − 1 sans lever (`loftGeneric.h:28-34, 88-93`, `loftBase.h:232`, `bssbuild.h:296`). Les sections sont unifiées (degré le plus haut, bornes de la première courbe) avant tout calcul (`loftBase.h:115-116`).
- **Loft à épine.** Le pied d'une section sur l'épine est le point le plus proche (`extrema_curve_curve`, tolérance `extrema_tol` = 1e-6, `bssbuild.h:237`) ou `spine(v[i])` quand `v` est imposé ; la tangente imposée est celle de l'épine, mise à l'échelle par l'espacement des pôles de la colonne ; pour une section rationnelle, composante de poids nulle (`bssbuild.h:118-157`).
- **Gordon.** Les courbes u et v doivent se croiser à `tol` près (`extrema_tol` par défaut) et aux mêmes paramètres sur toutes les courbes d'une famille : seuls les paramètres de croisement avec la première courbe de l'autre famille sont calculés (`bssbuild.h:641-642`), puis chaque croisement est contrôlé (`bssbuild.h:655-659`). Le résultat est non rationnel.
- **Surface à n côtés.** Domaine : polygone régulier inscrit dans le cercle unité, B-spline bicubique sur [−1, 1]² à découper par ce polygone ; côtés dans le sens trigonométrique vu du côté des normales P′ × X ; un facteur constant sur la direction transverse d'un côté ne compte pas ; tous les poids sont relatifs à la taille du trou (`nsided.h:8-40`, tests « length_of_the_cross_directions », « scale »). `angular_tol` et `angle` sont des sinus d'angle (`nsided.h:111, 129`).
- **Repère mobile.** `Frame3<T>` (o, x, y, z), z tangente unitaire, (x, y, z) direct (`movingframe.h:284`). `u` hors bornes est ramené dans `[u1, u2]` (`movingframe.h:287`). À une cassure, le repère est celui du morceau suivant (`movingframe.h:30-32`).
- **Jonction.** `join_surfaces` garde les paramètres de `a` bit pour bit ; `b` est placé au-delà du côté par une application affine rendue dans `map` ; `deviation ≤ tol` ; `knots_removed` vaut 0 pour C0, 1 pour C1, p pour deux morceaux d'un même polynôme (`bssjoin.h:13-31`). `join` (bsctools) décale les nœuds de la seconde courbe en `k1_end + (k − k2_start)` (`bsctools.h:594-607`).
- **Contraintes.** Courbe : `(u, valeur, ordre de dérivée)` ; surface : `(u, v, valeur, du, dv)` (`bscinterp.h:800`, `bssinterp.h:8-10`). Une ligne dont l'ordre dépasse le degré est nulle (`bssinterp.h:269-270`, `bssapprox.h:106-107`).
- **Tolérances et constantes par défaut** (`gbs/gbsconstants.h`) : `extrema_tol` 1e-6 (l. 113) ; `approx_dev_max` 1e-3, `approx_dev_avg` 1e-4, `approx_max_iter` 200, `approx_min_span_fraction` 0,33, `approx_sample_count` 30, `approx_max_sample_points` 5000, `default_poles_per_degree` 2 (l. 125-139) ; `bs_conversion_dev` 0,01, `bs_conversion_np` 100, `bs_conversion_degree` 5, `loft_v_degree_max` 3 (l. 145-148) ; `interp_sparse_threshold` et `approx_sparse_threshold` 100 (l. 63-64) ; `interp_band_max_growth` 1e4 (l. 77) ; `parallel_batch_min_size` 8 (l. 107) ; `brep_default_tolerance` 1e-6 (l. 36, défaut de `loft_pieces`).
- **Exceptions.**
  - Interpolation : `std::domain_error` si p < 1 ou n ≤ p (`check_degree`, `bscinterp.h:732`) ; `std::invalid_argument` pour des paramètres non finis, non strictement croissants ou en nombre différent des points, pour des points confondus ou non finis, pour un système singulier (`bscinterp.h:44-48, 624-654`) ; `std::length_error` pour une grille mal dimensionnée (`bssinterp.h:191-194, 349-352`).
  - Approximation : `std::length_error` si n_poles < p + 1 ou n_poles > n_points (`bscapprox.h:46-60`, `bssapprox.h:17-34`).
  - Loft : `std::length_error` pour moins de deux courbes (`bssbuild.h:252-255`) ; `std::invalid_argument` pour des `v` invalides, deux sections au même point de l'épine, un système singulier (`bssbuild.h:256-268, 182-183`, `loftBase.h:42-46`) ; Gordon : `std::invalid_argument` si le réseau ne se croise pas (`bssbuild.h:607, 658`).
  - `fill_n_sided` : `std::invalid_argument` (données refusées, liste en tête de `nsided.h:53-60`), `std::runtime_error` (tolérances non atteintes, factorisation impossible).
  - `MovingFrame` : `std::invalid_argument`, `std::domain_error`, `std::runtime_error` (`movingframe.h:193-197`).
  - `blossom`, `extrapolated`, `extrapolated_v`, `extrapolated_v_by_lengths`, `slowest_across_v`, mise en forme (contraintes répétées) : `std::invalid_argument`.
  - `join_surfaces`, `join_curves` ne lèvent pas : `std::nullopt` (`None` en Python).
  - `join` de surfaces (`bsstools.h`) : `std::runtime_error("Not implemented")` si les nœuds v diffèrent.
- **Solveurs.** Interpolation de points : LU bande sans pivot, repli sur LU creuse (`SparseLU`) ou dense à pivot partiel avec contrôle des pivots et de `rcond` (`bscinterp.h:67-81, 244-254, 415-449`). Grille : deux LU denses 1D (`bssinterp.h:161-162`). Moindres carrés : équations normales, LDLT dense ou creuse (`bscapprox.h:23-36`) ; grille : deux LDLT 1D (`bssapprox.h:66-67`) ; contraintes dispersées de surface : QR dense (`bssapprox.h:137`). `fill_n_sided` : `Eigen::SimplicialLDLT` sur les équations normales sommées en bande (`nsided.h:290-361, 496`).
- **Parallélisme.** Les lots (`interpolate` et `approx` sur un vecteur de jeux de points) passent par `build_batch`, parallèle au-delà de `parallel_batch_min_size`, résultat identique bit pour bit à la boucle série, exceptions propagées (`bscinterp.h:769-781`, `tests_batch_build.cpp`). `parallel_batch_min_size` est une variable globale modifiable (`gbsconstants.h:107`). Des `std::transform` internes utilisent `GBS_PAR_EXEC` (`bssbuild.h:39, 56, 173, 188`, `bscinterp.h:143`, `bscapprox.h:486`). `build_intersections` attrape les exceptions hors de la boucle parallèle (`bssbuild.h:597-602`). Aucun état partagé entre deux appels.

### Limites connues

- **`moved_to_constraints` de courbe ne convertit pas ses contraintes.** La fonction calcule `constraints_delta` puis passe `constraints` (valeurs absolues) à `moved_to_constraints_delta` (`bscshaping.h:146, 155`). La version surface passe bien les écarts (`bssshaping.h:199-201`). `move_to_constraints` de courbe en hérite (`bscshaping.h:161`). Aucun test C++ ni Python ne couvre ces deux fonctions ; elles sont exposées en Python (`gbsBindShaping.h:95-117`).
- **Mise en forme en `double` seulement.** `Eigen::VectorXd` codé en dur (`bscshaping.h:37-38`, `bssshaping.h:56-57`) ; `BSCurve` et `BSSurface` non rationnelles seulement. Les deux en-têtes n'ont pas de `#pragma once`.
- **`approx(crv, u1, u2, …)` ignore `u1` et `u2`** : toute la courbe est échantillonnée (`bscapprox.h:468-470`, commentaire explicite ; test « curve_approx_overloads_smoke_PR4 »).
- **Pas de moindres carrés pondérés** (`bench/APPROX_AUDIT.md` B3, `NURBS_AUDIT.md` l. 128).
- **`refine_approx`** : s'arrête sans atteindre la tolérance si aucun intervalle n'est assez ouvert (`bscapprox.h:244-248`) ou si n_poles ≥ n_points − 5 (`bscapprox.h:263`) ; rien ne le signale à l'appelant. Chaque passe refactorise tout (`APPROX_AUDIT.md` A4). Le nombre de pôles de départ, 2 p, ne dépend pas des données (`bscapprox.h:65`, `APPROX_AUDIT.md` C5).
- **Approximation de surface sous contraintes** : QR dense, coût cubique ; aucun test direct trouvé (`bssapprox.h:89-157`).
- **Interpolation de surface sous contraintes** : « TODO sort Q by contrain order to get a block systen » (`bssinterp.h:256`) ; `build_poles` correspondant marqué « Use it at your own risks! » mais exposé en Python.
- **Loft.** Pas de loft fermé ou périodique en v. Loft à épine et `loft_approx` non exposés en Python. `loftbs` et `gordonbs` n'acceptent que des `BSCurve` non rationnelles en Python ; `gordon` rend toujours une `BSSurface` non rationnelle (`bssbuild.h:669`). Le test « loft_with_spine » porte « TODO: Fix shape » et n'a aucune assertion (`tests_bssbuild.cpp:305-351`). `loft_approx` : la tolérance d'ajustement vérifiée est 1e-3 avec les nœuds des sections ; la surcharge à nombre de pôles donné n'est vérifiée que sur la taille du résultat (`tests_bssbuild.cpp:590-612`). Interpolation exacte de sections rationnelles avec épine : convention de poids constant, problème dit mal posé (`bssbuild.h:435-439`).
- **Surfaces balayées (§ 10.4), « swung » (§ 10.2), Coons (§ 10.5.2) : non implémentées** dans ce thème (`bench/NURBS_AUDIT.md` l. 137). Le balayage existe côté BREP (`gbs-brep/pipe.h`).
- **`fill_n_sided`** (`brep6_pr02_nsided.md` § 8, `nsided.h`) : 3D et bicubique seulement ; trou convexe à chaque coin (refus sinon) ; au moins trois côtés ; sur l'octant de sphère, la surface s'écarte de 4 à 8 % du rayon sans sphère guide (8,3 % dans le test « sphere », moins de 1e-3 avec, test « guide_sphere ») ; coût : 64 carreaux, 4 489 pôles, 0,5 s pour l'octant ; précision limitée à quelques 1e-6 sur une surface exacte à cause du poids 1e5 des côtés ; mémoire d'un ajustement environ 70 MB à 64 carreaux, 300 MB et 1,6 s à 128 (`nsided.h:41-43`) ; seuils codés en dur (32 échantillons par côté pour les contrôles, 1e-6 pour une direction transverse le long de sa courbe, grille de sondes 25 × 25 : `nsided.h:544, 553, 577`).
- **`MovingFrame`** : 3D seulement ; Frenet refusé où la courbure s'annule et sur une courbe sans dérivées secondes ; contrôles sur 32 échantillons par morceau, 40 bissections au plus ; rotation minimale limitée à 65 536 stations ; seuils 1e-10 et 1e-9 codés en dur (`movingframe.h:26-28, 228, 238, 268`) ; pas de binding Python.
- **`join_surfaces`, `join_curves`** (`bssjoin.h:33-35`, `brep4_pr01ter_join_bsplines.md` § 5) : surfaces non rationnelles, pincées (clamped) à toutes leurs bornes ; les normales doivent s'accorder ; un côté réduit à un point n'est pas un côté ; une jonction seulement G1 (vitesses qui varient le long du côté) reste C0 ; `join_curves` ne met pas à l'échelle la seconde courbe ; `SurfaceJoin` exposé en 3D seulement ; tolérance relative des nœuds 1e-10 codée en dur (`bssjoin.h:322`).
- **`join` de surfaces (`bsstools.h:187`)** : `std::runtime_error("Not implemented")` dès que les nœuds v diffèrent (« TODO insert v knots », `bsstools.h:197-204`) ; pas de moyenne de la rangée commune (la première rangée de srf2 est ignorée, `bsstools.h:225-229`) ; `std::vector<double>` codé en dur (`bsstools.h:238`).
- **Prolongements historiques** (`extention_to_point`, `extended`, `extention_to_curve`, `extention`) : 100 échantillons codés en dur (`bsstools.h:146`), `nPolesV() * 10` points (`bsstools.h:316`), `double` codé en dur (`bsstools.h:145`) ; tests sans assertion pour les surfaces (`tests_bssurftools.cpp:87-147`). Dans `extention_to_point` à `u_new` calculé, `u_new = u + dl * du` avec `du = dl / |t|` (`bsctools.h:973-976`) : la longueur est comptée deux fois (déduit de la lecture, non testé). Prolongement exact disponible : `extrapolated` et `extrapolated_v` (blossom), mais `extrapolated_v` n'existe que dans la direction v et exige des nœuds pincés.
- **`split_u`, `split_v`** : bornes contrôlées par `assert` seulement (`bsstools.h:265, 290`).
- **Raccords `c2_connect` / `c3_connect` « ellipse »** : « TODO check if p1 == p2 » (`bsctools.h:743, 764, 839`) ; `c3_connect(crv1, crv2, e)` est gabarit sur `dim` mais ne compile qu'en 2D (retour `BSCurve<T, 2>`, `bsctools.h:836-837`) ; `c2_connect<T, dim>(…, e)` déclare le degré comme `T deg = 3` et calcule un `u` inutilisé (`bsctools.h:793, 805`).
- **`unify_knots(pk1, pk2, degree)`** déprécié : « Suspicious, I guess it contains error but yet required for compilation » (`bsctools.h:475-476`).
- **Tests sans assertion** : `tests_foils.cpp` (les trois cas), `tests_bssurftools.cpp` « extention », `tests_bssbuild.cpp` « loft_with_spine », `test_BSSurface.py::test_loft`. Les rendus sont derrière `TEST_PLOT_ON` ou `PLOT_ON = false`.
- **`float`** : seul `blossom` est testé en `float` (`tests_bsctools.cpp:604`) ; les tests d'extension gardent `using T = float` en commentaire (`tests_bsctools.cpp:402, 468`).

### Performances

- **Interpolation de courbe, C++** (`bench/INTERP_AUDIT.md`, 2026-06-14, clang-21 `-O3 -march=haswell`, double, dim 3, degré 3, meilleur de N) : avant, 800 points 269,9 ms ; après solveur bande creux, 4,53 ms (environ 60 ×). Balayage en degré à n = 200 : p = 9 de 87,0 ms à 3,7 ms.
- **Interpolation de surface sur grille, C++** (même fichier, bidegré (3, 3)) : N = 32 de 606 ms à 0,413 ms (1467 ×) ; N = 16 de 7,38 ms à 0,113 ms ; croissance de N⁶ à N².
- **Interpolation, LU bande, comparaison OCCT** (`bench/COMPARE_AUDIT.md` et `bench/results_compare_occt.txt`, 2026-06-19, OCCT 8.0.0, 64 fils matériels, `-O3` Release) : 800 points 0,1133 ms contre 0,1254 ms (`GeomAPI_Interpolate`), rapport 1,1 à 1,3 à toutes les tailles ; 10 × par rapport à l'origine à 800 points (1,16 → 0,115 ms). Chemin général `build_poles(constrPoint)` : 1,09 à 1,27 × OCCT.
- **Approximation de courbe, C++** (`bench/APPROX_AUDIT.md`, 2026-06-16, degré 3, n_poles = n/4) : 800 points de 72,1 ms (QR dense) à 1,04 ms (environ 69 ×). Contre OCCT `GeomAPI_PointsToBSpline` (`results_compare_occt.txt`, section [8]) : 2,63 × à 800 points, 9,09 × à 100 ; comparaison non strictement équivalente (pôles fixes contre nœuds adaptatifs).
- **Approximation de surface sur grille** (`APPROX_AUDIT.md`, bidegré (3, 3), n_poles = (N/2)²) : N = 32 de 166,8 ms à 0,039 ms (environ 4300 ×).
- **Python contre scipy et geomdl** (`bench/python/results_build.md`, 2026-06-19, script `bench/python/compare_build.py`, médiane en ms) : interpolation degré 3, 800 points : pygbs 0,2258, scipy 0,2352, geomdl 16 002 ; 50 points : 0,0183 contre 0,1028 (scipy). Approximation (N/4 pôles) : 800 points pygbs 1,2658 contre scipy 0,8258 ; 100 à 400 points, pygbs devant de peu.
- **Lots** (`bench/PARALLEL_AUDIT.md`, 64 cœurs) : gain de `build_batch` 3,08 × (interpolation) et 4,26 × (approximation) à K = 8, 11,4 × et 18,7 × à K = 128 ; seuil de rentabilité vers K = 3 à 4.
- **Loft** : `bench/bench_loft.cpp` (2026-06-15) compare la résolution par colonne et la résolution groupée ; aucun chiffre publié dans `bench/*.md` ni dans News (« v-system factorized once, batched pole solves (#40) » sans valeur).
- **`fill_n_sided`** : 0,5 s pour l'octant à 64 carreaux (`brep6_pr02_nsided.md` § 8) ; 70 MB à 64 carreaux, 300 MB et 1,6 s à 128 ; avec sphère guide 340 MB et 7 s jusqu'à 128 carreaux (`nsided.h:41-50`, News l. 13). Machine non précisée.
- **`MovingFrame`, `join_surfaces`, mise en forme, Gordon** : aucun chiffre trouvé.
- News v0.5.0 résume : interpolation « ~10x on an 800-point build », approximation « 2.5–9x vs OCCT ».

### Exemples et illustrations existants

- **Images de `ReadMe.md`** : `img/foilApproximation.png` (approximation d'un nuage de points), `img/pointSurfInterp.png` (interpolation de surface), `img/loft.png` (loft), `img/surf_approx.png` (approximation de surface). `img/SurfaceExtension.png` est utilisée par `News.md` (22 may 2021). Leur date et le code qui les a produites ne sont pas tracés.
- **Notebooks `docs/sources/theory/`** (aucun ne contient de sortie enregistrée) :
  - `continuity.ipynb` (10 cellules) : profil approché depuis `tests/in/e1098.dat`, bord d'attaque coupé, raccord par `gbs.interpolate(begin, end, constraints, p)`, `gbs.join`, `removeKnot`, contrôle de la tangente et de la courbure par assertions. Dépend de `pygbs.plotlyplot` (plotly). Les appels existent dans les bindings actuels. Le titre « Build C3 connection » ne correspond pas aux variables `c2_0`.
  - `foils_param.ipynb` (7 cellules) : `gbs.approx(pts=…, deg=5, d_max=…, d_avg=…)` avec deux tolérances, puis `gbs.interpolate_cn(pts, 5)` ; tracés plotly du profil et de la courbure. Appels conformes aux bindings actuels. Une seule cellule Markdown par section, pas de texte explicatif.
  - `gordon.ipynb` (13 cellules) : construit à la main `Lu` (`gbs.loftbs`), `Lv`, `T` (`gbs.build_poles` de grille), unifie les nœuds par `insertKnotU/V`, somme les pôles ; n'appelle pas `gbs.gordonbs`. Dépend de pyvista (`pygbs.vistaplot`). Faute dans le titre (« biderectional »). Deux cellules vides.
  - `loft.ipynb` (21 cellules) : démonstration mathématique du loft (système linéaire en v), puis construction à la main avec `numpy.linalg.inv` et `gbs.basis_function` ; n'appelle pas `gbs.loft`. Dépend de pyvista ; utilise `plotter.show(jupyter_backend='panel')`, backend à vérifier avec la version de pyvista visée (non vérifié ici).
- **Exemple Python testé** : `docs/sources/examples/gbs_examples.py:545-576`, pale : profil par `gbs.approx(pts, 5, n_poles, u, True)`, bords d'attaque et de fuite par `gbs.c3_connect`, `gbs.join`, puis `gbs.loft(secs, 3)`.
- **Tests C++ qui feraient de bons exemples** :
  - `tests_bsinterp.cpp` « interp1 », « interp_C1 », « interp_C2 », « multi_constrained_general » (spline cubique naturelle).
  - `tests_bscapprox.cpp` « approx_simple », « approx_refined », « approx_curve » (cercle approché, écart 1,95e-4).
  - `tests_bssbuild.cpp` « loft », « loft_averaged_chord_param_71 », « loft_with_spine_imposed_v », « loft_rational_with_spine_approx », « gordon_bss », « gordon_foils ».
  - `tests_nsided.cpp` « paraboloid_and_saddle », « sphere », « guide_sphere ».
  - `tests_movingframe.cpp` « rotation_minimizing_on_a_helix », « closed_path » (trèfle).
  - `tests_bssjoin.cpp` « pieces_joined_back », « a_kink_stays_a_knot », « curves ».
  - `tests_bsctools.cpp` « blossom », « extrapolated », « cn_connect », « c2_connect_2d ».
  - `tests_foils.cpp` « type2_blade » (ligne de cambrure, loi d'épaisseur, bords, positionnement), sans assertion.
- **Tests Python** : `test_BSCinterp.py::test_cn`, `test_c1_2d`, `test_constrained_2d` ; `test_BSSurface.py::test_gordon`, `test_join_surfaces` ; `test_nsided.py::test_octant` ; `test_shaping.py::test_move_surf_point` ; `test_BSCurveTools.py::test_blossom`.
- **Note d'illustration** : `brep6_pr02_nsided.md` § 7 décrit des rendus en bandes zébrées (hexagone dans un paraboloïde, pentagone dans une selle, octant de sphère).
- `gbs-render/examples/` (`vtk_render.cpp`, `vtk_interaction.cpp`) : non lus en détail ; `vtk_render.cpp` appelle des fonctions du thème (grep).

### Points d'attention pour la doc

- **Exemple du `ReadMe.md` périmé.** Il appelle `gbs.interpolate_cn_3d_d(constraints, degree, mode)` ; ce nom n'existe dans aucun binding compilé. `python/pybind_interp.cpp` définit `interpolate_cn_3d` dans un module `pygbs` à part, absent de `python/CMakeLists.txt` (seul `gbsbindinterp.cpp` y figure). Le nom actuel est `gbs.interpolate_cn(pts, p, mode)`.
- **Noms Python différents du C++.** `loft_generic` → `loftbs` ; `gordon` → `gordonbs` ; `interpolate` → `interpolate_cn`, `interpolate_c1`, `interpolate_c2`, `interpolate` (contraintes générales) ; `add_dimension` de courbe → `to_bscurve_3d` ; `build_segment/circle/ellipse` suffixés `1d/2d/3d`. `gbs.loft` (courbes quelconques, conversion par approximation) et `gbs.loftbs` (B-splines) sont deux chemins différents.
- **`gbs.extended` de surface pointe sur `extention`** (`gbsBindSurfaceTools.h:81-89`) : le nom Python annonce la surface prolongée, la fonction liée rend la bande de prolongement seule. À trancher avant de documenter.
- **`gbs.extention_to_point` est défini deux fois** à l'identique (`gbsBindCurveTools.h:65-97`) ; la surcharge à `u_new` n'est pas exposée.
- **Docstrings Python fausses ou interverties.**
  - `gbs.join` de surfaces : « in v direction » alors que le collage se fait le long de u (`gbsBindSurfaceTools.h:35`, `bsstools.h:217-243`).
  - `gbs.approx(crv, deviation, tol, p, n_poles, bp)` porte la docstring « between 2 parameters » et la surcharge `(crv, u1, u2, …)` celle de la forme simple (`gbsbindapprox.h:120, 140`) ; de plus `u1, u2` sont ignorés.
  - `interpolate_c1` avec dérivées données est décrit « with specified curvature » (ce sont les tangentes) (`gbsBindInterpCurve.h:97, 126`).
  - Arguments nommés `k_flaut_u`, `k_flaut_v` (`gbsbindapprox.h:228-229`) ; `bp` pour `np` ; premier argument de `moved_to_constraints_delta` de surface nommé `poles` (`gbsBindShaping.h:155`).
  - `to_bssurface_3d` : « Convert 2d curve to 3d curve » (`gbsbind.cpp:376`).
- **Correspondance `interpolate_c1` / `interpolate_c2`** (`gbsBindInterpCurve.h:34-127`) : `interpolate_c1(points)` = Hermite cubique, tangentes de Bessel ; `interpolate_c1(points + tangentes)` = Hermite cubique ; `interpolate_c2(points + tangentes)` = quintique, dérivées secondes calculées ; `interpolate_c2(points + tangentes + dérivées secondes)` = quintique. À présenter en tableau.
- **Dérivée calculée mise à zéro aux extrémités.** Avec `add_computed`, la dérivée ajoutée est annulée au premier et au dernier point (`bscinterp.h:707-709`, commentaire « Natural BSCurve if nc == 2 »). Pour `nc = 1` (`interpolate_c1(points)`), c'est la tangente d'extrémité qui vaut zéro (déduit du code ; `NURBS_AUDIT.md` l. 122 ne décrit que le cas de la dérivée seconde). À vérifier par un essai avant de le documenter.
- **Deux fonctions nommées `approx` de surface aux retours différents** : la grille rend des pôles, les contraintes rendent une `BSSurface` (`bssapprox.h:36, 89`). La première n'est pas exposée en Python : pas d'approximation de surface sur grille directe en Python.
- **Surcharges nombreuses.** `approx` a une quinzaine de surcharges de courbe, `loft` une douzaine, `c2_connect` six. Deux surcharges `c2_connect(crv1, crv2, e)` coexistent (2D spécialisée `bsctools.h:740`, générique `bsctools.h:778`) avec des constructions différentes : en 2D, c'est la première qui est choisie. La doc gagnerait à présenter des familles plutôt que la liste.
- **Fautes dans les noms publics** : `extention`, `extention_to_point`, `extention_to_curve` (pour « extension ») ; `adimensionnal` ; `get_constrain` ; `build_derivate` ; tests « build_elipse », « build_lenght », fichiers `tests_curves_shapping.cpp`, `tests_surfaces_shapping.cpp` ; docstring « Gordon's algorythm ».
- **API dupliquées.** Trois façons de joindre : `join` (C0, moyenne du pôle commun), `join_curves` / `join_surfaces` (retrait du nœud, `optional`), `join` de surfaces de `bsstools.h` (ancien, nœuds v identiques exigés). Deux façons de prolonger : `extended*` / `extention*` (interpolation, approché) et `extrapolated` / `extrapolated_v` (blossom, exact). Deux dérivées de courbe : `build_derivate` et `derivative_curve` (News v0.5.0, hors thème). Trois ellipses et cercles : `build_circle`/`build_ellipse` (complets, plan xy) et `build_circle_arc`/`build_ellipse_arc` de `bselementary.h` (hors thème).
- **Fonctions dépréciées encore publiques** : `unify_curves_degree`, `unify_curves_knots`, `unified_curves`, `unify_knots(pk1, pk2, degree)`.
- **Commentaires d'en-tête à jour mais doxygène ancien incohérent** : `build_ellipse` annonce `@return BSCurve<T, dim + 1>` et rend `BSCurveRational<T, dim>` (`bscbuild.h:40-43`) ; `loft_generic` parle de « surface or curve » ; `c3_connect(…, e)` annonce `BSCurve<T, 2>` avec `@tparam dim`.
- **Références de lignes des audits périmées** : `bench/INTERP_AUDIT.md`, `APPROX_AUDIT.md` et `NURBS_AUDIT.md` citent des lignes d'avant les refontes (par exemple `gordon` à `bssbuild.h:562`, maintenant `:669`). `NURBS_AUDIT.md` l. 135 note encore l'écart de paramétrisation du loft (#71) comme ouvert dans son tableau, alors que le code et News v0.5.0 le donnent corrigé.
- **Zone frontière BREP.** `fill_n_sided`, `join_surfaces`, `join_curves`, `loft_pieces`, `extrapolated_v*`, `MovingFrame`, `clamp_poles` sont nés de PR BREP mais sont de la géométrie pure, utilisables seuls. Côté géométrie, documenter : la définition d'un ruban et de sa direction transverse, le domaine polygonal et le découpage, les tolérances et le critère d'arrêt, la sphère guide, l'application affine de `join_surfaces`. Laisser à la doc BREP les raccords de sommet, `unify_faces`, `make_pipe`, `sewn_shell`.
- **Ce qui manque de tests** : `moved_to_constraints` et `move_to_constraints` de courbe ; `approx` de surface sous contraintes ; `loft(vector<shared_ptr<Curve>>)` en C++ ; `extrapolated_v` et `slowest_across_v` en Python (`loft_pieces` et `extrapolated_v_by_lengths` ne le sont que par `test_brep_shell.py`, un test BREP) ; `c2_connect(crv1, crv2)` et `c2_connect<T, dim>(…, e)` ; `clamp_poles` ; `to_bs_curve` ; prolongements de surface (aucune assertion) ; `interpolate` de surface sous contraintes (seuls les refus sont testés).
- **Figures utiles** (à produire par des rendus réels) :
  - interpolation d'un même nuage en `EQUALLY_SPACED`, `CHORD_LENGTH`, `CENTRIPETAL` ;
  - interpolation Cn contre Hermite C1 / C2 avec les tangentes tracées ;
  - approximation d'un profil : points, courbe, pôles, puis écart max en fonction du nombre de pôles (`refine_approx`) ;
  - loft de trois sections avec les iso-v, et le même avec `v` uniforme contre corde moyennée (cas de « loft_averaged_chord_param_71 ») ;
  - loft à épine contre loft simple ;
  - réseau de Gordon avec `Lu`, `Lv`, `Tuv` et le résultat (le notebook en donne la matière) ;
  - surface à n côtés : domaine polygonal dans [−1, 1]², rubans avec leurs directions transverses, zébrures à travers les bords, octant avec et sans sphère guide ;
  - repère à rotation minimale contre Frenet le long d'une hélice ;
  - `join_surfaces` : deux carreaux, le nœud de jonction retiré, cas du pli conservé ;
  - `extrapolated` contre `extended` sur une même courbe ;
  - `moved_to_point` : courbe avant et après, pôles déplacés.

## Thème D : Analyse, extrema et projection, intersections

Périmètre : analyse des courbes et des surfaces (longueur, abscisse curviligne, courbure, normales, discrétisation, aire), points les plus proches (extrema, projection par Newton et par subdivision), intersections courbe-courbe, courbe-surface et surface-surface de `gbs/intersect/`. Les parties topologiques (classify, section, split, boolean) sont hors périmètre ; `minimize.h` et `quadrature.h` ne sont cités que comme dépendances.

Tous les en-têtes sont dans le namespace `gbs`. Les fonctions internes sont dans `gbs::analysis_detail`, `gbs::bssanalysis_detail`, `gbs::projection_detail`, `gbs::intersect_detail`.

---

### Analyse des courbes (`gbs/bscanalysis.h`, 1383 l., `gbs`)

Dépendances : `gbs/quadrature.h` (`integrate_kronrod`), `gbs/extrema.h`, `gbs/intersect/curve_pieces.h`, `gbs/curvebreaks.h` (`smooth_spans`), Boost.Math (`brent_find_minima`, `toms748_solve`, `gauss`, `gauss_kronrod`).

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `dev_from_points(points, BSCurve)` : écart d'un nuage à une courbe, rend (u du max, d max, d moyen) ; projections locales chaînées depuis le pied précédent | `bscanalysis.h:57` | — | `tests_bscapprox.cpp`, `tests_knotsfunctions.cpp` (appelant, pas de cas dédié) | — | — | — |
| `derivative_curve(BSCurve, k=1)` : hodographe, dérivée k-ième comme B-spline de degré p-k ; surcharge rationnelle `= delete` | `bscanalysis.h:96`, `:121` | NURBS Book A3.3 CurveDerivCpts, Eq. 3.8 (commentaire `:79`) | `tests_bscanalysis.cpp` : « derivative_curve_matches_point_derivatives », « derivative_curve_composition_and_high_order », « derivative_curve_line » | `test_BSCurve.py::test_derivative_curve` | `gbs.derivative_curve(crv, k=1)` (BSCurve 2D et 3D seulement, `gbsbind.cpp:472`) | News.md:211 |
| `length(crv, u1, u2, d=0, adaptive=true)` et `length(crv, d=0, adaptive=true)` (2 surcharges, gabarit `N` = 31 points) : longueur ; `d=1` rend ‖C'(u2)‖, `d=2` rend C'·C''/‖C'‖ en u2 ; `d>2` lève `runtime_error("Not implemented.")` | `bscanalysis.h:152`, `:186` | Gauss-Kronrod adaptatif (`integrate_kronrod`) ou Gauss-Legendre à N points (Boost, commentaire `:123`) | `tests_bscanalysis.cpp` : « integrate_kronrod_any_width » | — (utilisé dans `docs/sources/examples/gbs_examples.py:548`) | `gbs.length` (N=100, `adaptive=False`), `gbs.length_fast` (N=15, `adaptive=False`), `gbs.length_adaptive_15`, `gbs.length_adaptive_31` (`adaptive=True`) ; 2D et 3D ; `gbs.length(p1, p2)` est aussi la distance de deux points (`gbsbind.cpp:446-547`) | News.md:70 |
| `abs_curv(crv, u1, u2, n=30, p=3)` et `abs_curv(crv, n=30, p=3)` : fonction `BSCfunction` abscisse curviligne → paramètre, interpolée sur n échantillons uniformes en u | `bscanalysis.h:204`, `:384` | — | « abs_curv », « abs_curv_d » | — | `gbs.abs_curv` (2D, 3D, N=31, `gbsbind.cpp:393`) | — |
| `abs_curv_adaptive_discretzation(crv, u1, u2, n, p, tolerance=1e-3)` : paramètres raffinés (là où l12 + l23 diffère de l13) et longueurs cumulées | `bscanalysis.h:244` | — | indirect (« abs_curv_adaptive ») | — | — | faute dans le nom public (« discretzation ») |
| `abs_curv_adaptive(crv, [u1, u2,] n=30, p=3, tolerance=1e-3)` (2 surcharges) : même fonction s → u, échantillons raffinés | `bscanalysis.h:305`, `:325` | — | « abs_curv_adaptive » | — | `gbs.abs_curv_adaptive` (2D, 3D, `gbsbind.cpp:409`) | — |
| `curve_length_function(crv, [u1, u2,] n, p, tolerance)` (2 surcharges) : fonction inverse u → s | `bscanalysis.h:346`, `:364` | — | aucun | — | — | — |
| `arc_length_distrib_params(crv, [u1, u2,] s_lst, n_law=30)` et `(crv, [u1, u2,] n, law, n_law=30)` (4 surcharges) : paramètres aux abscisses normalisées données, ou suivant une loi s(ξ) | `bscanalysis.h:419`, `:455`, `:483`, `:505` | — | « arc_length_distrib_params » | `test_BSCurve.py::test_arc_length_distrib_params` | `gbs.arc_length_distrib_params` (4 surcharges, dim 1, 2, 3 ; `gbsBindDiscretize.h:74-112`) | News.md:185, News.md:58 |
| `uniform_distrib_params(crv, [u1, u2,] n, n_law=30)` (2 surcharges) : loi identité | `bscanalysis.h:526`, `:542` | — | « arc_length_distrib_params », « discretize » | `test_arc_length_distrib_params` (rejet u1 ≥ u2) | `gbs.uniform_distrib_params(crv, u1, u2, np, n_law=30)` : la surcharge sans bornes n'est pas exposée | News.md:58 |
| `refine_params_recursive(crv, dev_max, it_u1, it_u2, u_lst)` : insère le milieu tant que le sinus de l'angle des cordes dépasse `dev_max` | `bscanalysis.h:559` | — | indirect | — | — | utilitaire public, sans garde de profondeur autre que `knot_eps` |
| `deviation_based_params(crv, [u1, u2,] n, dev_max, n_max_pts=5000)` (2 surcharges) : n paramètres uniformes, plus les ruptures de `smooth_spans`, raffinés par déviation | `bscanalysis.h:598`, `:642` | — | « discretize_refined », « deviation_based_params_breaks_once » | `test_BSCurve.py::test_offset` (appel) | `gbs.deviation_based_params` (2 surcharges, défauts `np=30`, `dev=0.01`, `n_max_pts=5000`) | News.md:69 (#189), News.md:256 |
| `make_points(crv, u_lst, d=0)` : points (ou dérivées d'ordre d) aux paramètres, en parallèle | `bscanalysis.h:659` | — | utilisé par `tests_brep_wire.cpp`, `tests_halfedgemesh.cpp` | — | `gbs.make_points` (sans nom d'arguments, `gbsBindDiscretize.h:15`) | — |
| `discretize(crv, n)` : n points uniformes en abscisse curviligne ; `discretize(crv, n, dev_max, n_max_pts)` : raffiné par déviation | `bscanalysis.h:681`, `:697` | — | « discretize_basic », « discretize », « discretize_refined » | — | `gbs.discretize_curve_unif(crv, np)`, `gbs.discretize_curve(crv, np=30, dev=0.01, n_max_pts=5000)` | — |
| `discretize_with_params(crv, n, dev_max, n_max_pts)` : points et paramètres | `bscanalysis.h:716` | — | aucun | — | — | — |
| `tangential_direction(crv, u)`, `tangential_line(crv, u)` : tangente unitaire, axe tangent `ax1` | `bscanalysis.h:733`, `:748` | — | aucun cas dédié | — | `gbs.tangential_direction` (2D, 3D) ; `tangential_line` non exposé | voir Points d'attention (double enregistrement) |
| `left_normal(d)` : normale unitaire à gauche d'une direction plane | `bscanalysis.h:756` | — | indirect (« signed_curvature », « curvature_comb ») | — | — | News.md:66 |
| `signed_curvature(d1, d2)` et `signed_curvature(Curve<T,2>, u)` : (C' × C'') / ‖C'‖³, positive en tournant à gauche, 0 si C' = 0 | `bscanalysis.h:766`, `:777` | — | « signed_curvature » | — | — | News.md:66 |
| `normal_direction(Curve<T,2>, u)` : `left_normal(C')` ; `normal_direction(Curve<T,3>, u)` : normale principale par C' × C'' | `bscanalysis.h:790`, `:803` | — | « compute_rolling_ball » (indirect) | — | `gbs.normal_direction(crv, u)` (2D, 3D ; enregistré deux fois, `gbsbind.cpp:549` et `:649`) | — |
| `normal_line(crv, u)` : axe normal `ax1` | `bscanalysis.h:821` | — | indirect | — | — | — |
| `closest_curve(pt, begin, end, tol=extrema_tol)`, `closest_p_curve(...)` (plage de pointeurs) : itérateur sur la courbe la plus proche, projection globale de chaque courbe en parallèle | `bscanalysis.h:862`, `:875` | — | « closest_curve » | — | — | `nlopt_pr02_analysis.md` § 2.3 |
| `curvature(crv, u)` : ‖C' × C''‖ / ‖C'‖³ en toute dimension, 0 si C' = 0 | `bscanalysis.h:887` | identité de Lagrange hors 2D et 3D (commentaire `:881`) | « curvature_exact » | — | — | `nlopt_pr02_analysis.md` § 2.1 |
| `max_curvature_pos(crv, [u1, u2,] tol_x)` (2 surcharges) : {u, courbure} du maximum ; 8 échantillons par tronçon de nœuds (64 au moins), puis Brent | `bscanalysis.h:915`, `:933` | Brent (section dorée et interpolation parabolique, commentaire `:904`) | « max_curvature_pos », « max_curvature_pos_narrow_peak » | — | — | `nlopt_pr02_analysis.md` § 2.1 ; News.md:130 |
| `compute_rolling_ball(crv1, crv2, u1)` : plus grand cercle tangent à crv1 en u1 sans point de crv2 ni de crv1 ; rend (u2, centre, normales parallèles) | `bscanalysis.h:965` | Brent puis TOMS 748 (commentaires `:949`, `:1037`) | « compute_rolling_ball », « ..._review », « ..._corner », « ..._cases », « ..._splitter » | `test_BSCurve.py::test_compute_rolling_ball` | `gbs.compute_rolling_ball(crv1, crv2, u1)` (2D, double) | News.md:91 ; `nlopt_pr02_analysis.md` § 2.2 (périmée, voir Points d'attention) |
| `struct CurvatureCombPiece<T>` (`teeth`, `envelope`) et `curvature_comb(pieces, length, teeth=200, dev_max=0.05)` (3 surcharges : plage, liste entre accolades, courbe seule) : peigne de courbure d'une chaîne plane, dents en racine carrée de la courbure signée | `bscanalysis.h:1070`, `:1180`, `:1188`, `:1197` | — | « curvature_comb », « curvature_comb_chain » | — | — | News.md:64 |
| `struct AreaProperties<T>` (`area`, `centroid`) et `area_properties(pieces, max_gap=∞)` (3 surcharges) : aire signée et centre de gravité d'une chaîne plane fermée | `bscanalysis.h:1205`, `:1361`, `:1369`, `:1377` | théorème de Green ; Gauss-Kronrod 15 points, Gauss 7 points pour l'erreur (commentaires `:1213`, `:1338`) | « area_properties », « area_properties_narrow_span » | — | — | News.md:63 |
| internes `analysis_detail` : `normalized_arc_lengths_valid`, `span_samples`, `closest`, `chain_curve(s)`, `curvature_comb`, `green_moments`, `area_properties` | `bscanalysis.h:389`, `:825`, `:1076`, `:1211` | — | indirect | — | — | — |

### Analyse des surfaces (`gbs/bssanalysis.h`, 278 l., `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `discretize(srf, nu, nv)` : grille de nu × nv points, u d'abord, v à l'extérieur ; une boucle parallèle au-delà de `parallel_min_size`, première exception relancée | `bssanalysis.h:33` | — | `tests_bssanalysis.cpp` : « discretize_basic », « discretize_rethrows » | `test_BSSurface.py::test_normal_direction_and_discretize_with_normals` | `gbs.discretize_surface_unif(srf, nu, nv)` (dim 1, 2, 3) | News.md:55, News.md:201 (#89) |
| `normal_direction(Surface<T,3>, u, v)` : normale unitaire S_u × S_v ; à un pôle ou un sommet, limite extrapolée depuis l'intérieur (3 pas de 1e-4) ; `domain_error` s'il n'y en a pas | `bssanalysis.h:71` | — | « normal_direction_on_a_sphere_and_at_its_poles », « ..._of_a_plane_and_of_a_point », « ..._at_the_apex_of_a_cone », « ..._whatever_the_units », « ..._at_the_apex_of_a_double_cone » | `test_normal_direction_and_discretize_with_normals` | `gbs.normal_direction(srf, u, v)` (`ValueError`) | News.md:42 ; `base_utilities.md` |
| `discretize_with_normals(Surface<T,3>, nu, nv)` : points et normales sur la même grille | `bssanalysis.h:134` | — | « discretize_with_normals » | idem | `gbs.discretize_surface_with_normals(srf, nu, nv)` (3D) | `base_utilities.md:122` |
| `refine_params_u_recursive`, `deviation_based_u_params(srf, u1, u2, v, n, dev_max, n_max_pts)` : paramètres u d'une iso-v raffinés par déviation | `bssanalysis.h:159`, `:189` | — | aucun | — | — | — |
| `refine_params_v_recursive`, `deviation_based_v_params(srf, v1, v2, u, n, dev_max, n_max_pts)` : idem pour une iso-u | `bssanalysis.h:225`, `:256` | — | aucun | — | — | — |

### Extrema (`gbs/extrema.h`, 283 l., `gbs`)

Façade publique sur `gbs/intersect/projection.h`. Toutes les fonctions rendent la vraie distance (pas son carré, News.md:131).

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `check_bracket_bounds(bounds)` : lève `invalid_argument` si une plage n'est pas finie | `extrema.h:25` | — | « compute_rolling_ball_cases » (droite non bornée), `test_line_negative_parameter` | — | — | — |
| `extrema_curve_point(crv, pnt, u0, tol_x)` : Newton local ; `extrema_curve_point(crv, pnt, tol_u)` : minimum global par subdivision ; rend {u, d} | `extrema.h:53`, `:66` | méthode de Newton (commentaire `:36`) | `tests_extrema.cpp` : « PC », « PC_f », « true_distance_PC », « global_by_subdivision » | `test_BSCurve.py::test_extrema_true_distance`, `::test_line_negative_parameter`, `test_BSCinterp.py`, `test_BSCFunction.py` | `gbs.extrema_curve_point(crv, pnt, tol_u)` et `(crv, pnt, u0, tol_u)` ; dim 1, 2, 3 ; `tol_u` sans défaut | `nlopt_pr01_extrema.md` |
| `extrema_surf_pnt(srf, pnt, u0, v0, tol_x)` ; `extrema_surf_pnt(srf, pnt, tol_x, n_bracket={30,30})` ; rend {u, v, d} | `extrema.h:81`, `:97` | idem | « PS », « PS_f », « true_distance_PS », « pole_and_axis_starts », « no_second_derivatives » | `test_extrema_without_nlopt` | `gbs.extrema_surf_pnt(srf, pnt, u0, v0, tol_x=1e-6)` et `(srf, pnt, tol_x=1e-6, *, n_bracket_u=30, n_bracket_v=30)` | grille en mots-clés seulement en Python |
| `extrema_curve_curve(crv1, crv2, u10, u20, tol_x)` ; `(crv1, crv2, tol_x)` ; rend {u1, u2, d} | `extrema.h:108`, `:118` | idem | « CC », « CC_f », « true_distance_CC », « gauss_newton_and_diagonal_fallbacks » | `test_extrema_true_distance` | `gbs.extrema_curve_curve` (2 surcharges, `tol_x=1e-6`) | — |
| `extrema_curve_curve(Line<T,2>, Line<T,2>)` : intersection de deux droites 2D par déterminants, rend {l1, l2} | `extrema.h:134` | — | `tests_curves.cpp:300` (appel dans un cas de droites) | `test_line_negative_parameter` | `gbs.extrema_curve_curve(crv1, crv2)` (enregistré avant les génériques, `gbsbind.cpp:639`) | `TODO raise if //` (`extrema.h:134`) : droites parallèles non traitées (division par 0) |
| `extrema_curve_curve_lst(crv, first, last, tol_x)` : une courbe contre une liste de pointeurs, en parallèle (`transform_rethrow`) | `extrema.h:153` | — | « true_distance_CC » | — | — | — |
| `extrema_surf_curve(srf, crv, u_c0, u_s0, v_s0, tol_x)` ; `(srf, crv, tol_x, n_bracket={30,30,30})` ; rend {u, v, u_c, d} | `extrema.h:173`, `:188` | idem | « CS », « CS_f », « true_distance_CS », « newton_step_out_of_the_box » | `test_extrema_without_nlopt` | `gbs.extrema_surf_curve` (2 surcharges ; grille en mots-clés `n_bracket_u/v/w`) | ordre de retour (u, v, t) différent de `newton_curve_surface` (t, u, v) |
| `solve_coordinate(crv, iCoord, Xi, u0=nullopt, digits=20, maxit=20)` : u tel que la coordonnée iCoord vaut Xi | `extrema.h:197` | Newton-Raphson de Boost (`newton_raphson_iterate`, déduit du code, non cité en commentaire) | aucun | — | `gbs.solve_coordinate` (dim 1, 2, 3) | — |
| `max_coordinate(crv, iCoord, Xi, digits, maxit)`, `min_coordinate(...)` : Brent sur 1/x² et sur x² | `extrema.h:247`, `:266` | Brent (`brent_find_minima`, déduit, non cité) | « max_coordinate » (un seul cas, `min_coordinate` non testé) | — | `gbs.max_coordinate`, `gbs.min_coordinate` | voir Limites : `Xi` inutilisé |

### Projection par Newton et par subdivision (`gbs/intersect/projection.h`, 870 l., `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `newton_point_curve(c, p, t0, range, tol_x)` → {t, d} | `projection.h:470` | Newton à hessienne complète, repli Gauss-Newton puis Levenberg-Marquardt (en-tête `:7-13`) | via `extrema_curve_point` | — | — (via `gbs.extrema_curve_point` avec `u0`) | `nlopt_removal.md` § 3 |
| `newton_point_surface(s, p, u0, v0, box, tol_x)` → {u, v, d} | `projection.h:496` | idem | via `extrema_surf_pnt` | — | — | idem |
| `newton_curve_curve(c1, c2, s0, t0, range1, range2, tol_x)` → {s, t, d} | `projection.h:528` | idem | via `extrema_curve_curve` | — | — | idem |
| `newton_curve_surface(c, s, t0, u0, v0, range, box, tol_x)` → {t, u, v, d} | `projection.h:558` | idem | via `extrema_surf_curve` | — | — | idem |
| `project_point_curve(c, p, range, n, tol_x)` : n échantillons, Newton depuis les deux plus proches | `projection.h:596` | — | `tests_extrema.cpp` : « global_by_subdivision » (comme témoin de la grille) | — | — | sert aux intersections (`intersect_detail::project`, 17 échantillons) |
| `project_point_surface(s, p, box, nu, nv, tol_x)` | `projection.h:612` | — | indirect | — | — | sert aux surfaces hors 3D et à `project_on_surface` (5 × 5) |
| `closest_curve_curve(c1, c2, range1, range2, n1, n2, tol_x)` | `projection.h:631` | — | aucun appel trouvé dans les tests | — | — | plus appelée par `extrema.h` |
| `closest_curve_surface(c, s, range, box, n, nu, nv, tol_x)` | `projection.h:660` | — | indirect (dim ≠ 3) | — | — | repli hors 3D |
| `global_point_curve(c, p, range, tol_x)` | `projection.h:701` | séparation et évaluation (« best-first branch and bound », commentaire `:302`) | « true_distance_PC », « global_by_subdivision » | — | via `gbs.extrema_curve_point` sans `u0` | `nlopt_pr01_extrema.md` § 2.8 |
| `global_point_surface(s, p, box, tol_x, nu=30, nv=30)` | `projection.h:731` | idem (3D), grille sinon | « true_distance_PS », « pole_and_axis_starts » | — | via `gbs.extrema_surf_pnt` | idem |
| `global_curve_curve(c1, c2, range1, range2, tol_x)` | `projection.h:769` | idem | « true_distance_CC » | — | via `gbs.extrema_curve_curve` | idem |
| `global_curve_surface(c, s, range, box, tol_x, n, nu, nv)` | `projection.h:819` | idem (3D), grille sinon | « true_distance_CS » | — | via `gbs.extrema_surf_curve` | idem |
| internes `projection_detail` : `Model`, `cholesky_solve`, `minimize` (Newton amorti dans une boîte, 100 itérations, 30 demi-pas, reprise à travers une couture), `TwoBest`, `merge`, `two_best`, `samples`, `from_two_best`, `branch_and_bound` (`max_nodes` = 100 000), `flat_ratio` = 0,1, `flat`, `lower_bound` (4 surcharges), `to_plane`, `on_chord`, `on_patch`, `small_size` (1e-7 de la taille), `keep` | `projection.h:39-463` | Cholesky ; Levenberg-Marquardt (commentaire `:140`) | « gauss_newton_and_diagonal_fallbacks », « newton_step_out_of_the_box », « no_second_derivatives » | — | — | — |

### Boîtes et racines (`gbs/intersect/box.h`, 165 l. ; `gbs/intersect/polynomial.h`, 107 l. ; `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `struct Box<T, dim>` : boîte alignée sur les axes ; `empty`, `add(point)`, `add(Box)`, `inflate`, `overlaps(b, gap)`, `contains(Box ou point, gap)`, `distance(point)`, `distance(Box)`, `diagonal` | `box.h:19` | — | `tests_intersect_curves.cpp` : « boxes » | — | — | `brep2_pr01_intersect_curves.md` ; News.md:126 |
| `segment_overlaps(a, b, box, gap)` : segment contre boîte | `box.h:131` | test des tranches (« slab test », commentaire `:129`) | `tests_intersect_curve_surface.cpp` : « segment_and_box » | — | — | `brep2_pr02_curve_surface.md` § 3.3 |
| `box_of<T, dim>(points)` | `box.h:158` | — | `tests_step_read.cpp` (usage) | — | — | — |
| `polynomial_value(c, t)` | `polynomial.h:16` | Horner (commentaire `:14`) | « polynomial_roots » | — | — | — |
| `struct PolynomialRoots<T>` (`roots`, `extremes`) et `polynomial_roots(c, a, b)` : racines réelles sur [a, b], isolées entre les racines de la dérivée, bissection | `polynomial.h:25`, `:38` | isolement par les racines de la dérivée, bissection (commentaire `:32`) | « polynomial_roots », « lines_far_from_the_origin » | — | — | `brep2_pr02_curve_surface.md` § 3.1 |

### Morceaux de courbes et de surfaces (`gbs/intersect/curve_pieces.h`, 261 l. ; `gbs/intersect/surface_pieces.h`, 259 l. ; `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `struct CurvePiece<T, dim>` : [a, b], pôles homogènes (w x, w), `bezier`, `box`, `flatness`, `first`, `last`, `chord()`, `size()` | `curve_pieces.h:37` | — | indirect | — | — | — |
| `class CurvePieces<T, dim>(crv, samples=8)` : `pieces(a, b)` (segments de Bézier d'une B-spline, rationnelle ou non, sinon un morceau échantillonné par tronçon lisse), `split(piece)` (moitiés), `curve()` | `curve_pieces.h:114`, `:220`, `:237` | décomposition de Bézier `bezier_poles` (NURBS Book A5.6, News.md:135), de Casteljau en t = 1/2 en coordonnées homogènes (commentaire `:242`) | `tests_intersect_curves.cpp` : « review_pieces_ulp_bounds » ; indirect partout | — | — | `brep2_pr01_intersect_curves.md` § 3.1 ; `brep2b_pr07_tangent_tolerances.md` § 5 |
| `struct SurfacePiece<T>` : boîte {u1, u2, v1, v2}, pôles homogènes (u le plus rapide), `nu`, `nv`, `box`, `flatness`, `centre`, `normal`, `size()`, `center()`, `pole(i, j)` | `surface_pieces.h:31` | — | indirect | — | — | — |
| `class SurfacePieces<T>(srf, samples=6)` : `pieces(box)` (carreaux de Bézier, sinon un carreau échantillonné), `split(piece, along_u)`, `longer_along_u(piece)`, `surface()` ; 3D seulement | `surface_pieces.h:53`, `:211`, `:224`, `:239` | NURBS Book A5.7 par A5.6 sur chaque ligne et colonne (commentaire `:94`) ; de Casteljau | indirect (`tests_extrema`, `tests_intersect_*`) | — | — | `brep2_pr02_curve_surface.md` § 3.2 |
| internes `intersect_detail` : `cartesian`, `distance_to_segment`, `closest_on_chords` | `curve_pieces.h:51-110` | — | indirect | — | — | appelés aussi par `gbs-brep/mesh.h` |

### Intersection courbe-courbe (`gbs/intersect/curves.h`, 804 l., `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `struct IntersectOptions<T>` : `tol` = `extrema_tol` (1e-6), `angular_tol` = 1e-3 (sinus), `max_pairs` = 200 000, `closed_forms` = true, `max_turn` = 0,05 rad | `curves.h:35` | — | tous les `tests_intersect_*` | `test_intersect.py` | arguments `tol`, `angular_tol`, `max_pairs`, `closed_forms` des fonctions de `gbs.intersect` ; `max_turn` non exposé | `brep_palier2.md` § 2.1 |
| `struct CurveCurveHit<T, dim>` (`t1`, `t2`, `p`, `tangent`), `struct CurveOverlap<T>` (`t1a`, `t1b`, `t2a`, `t2b` ; t2a > t2b si sens opposés), `struct CurveCurveResult<T, dim>` (`hits`, `overlaps`, `complete`) | `curves.h:46`, `:56`, `:62` | — | idem | `test_curves` | `gbs.intersect.CurveCurveHit2d/3d`, `CurveOverlap`, `CurveCurveResult2d/3d` (lecture seule) | — |
| `intersect(c1, a1, b1, c2, a2, b2, o)` et `intersect(c1, c2, o)` : tous les croisements et toutes les portions communes, en dimension quelconque | `curves.h:269`, `:799` | subdivision (boîtes, « fat line », commentaire `:213`), Gauss-Newton sur \|c1(s) - c2(t)\|² avec sortie de selle (`refine`, `:71`) ; le nom « Bézier clipping » n'est pas cité dans le code | `tests_intersect_curves.cpp` : « segments », « circles_and_lines », « bsplines », « curves_3d », « robustness », « limits », « review_seam_overlap », « review_grazing », « review_overlap_within_tol », « review_seam_crossing », « review_parallel_budget », « review_false_overlap », « review_clipped_tangent_arc » | `test_intersect.py::test_curves`, `::test_none_refused` | `gbs.intersect.curves(c1, c2, range1=None, range2=None, tol=1e-6, angular_tol=1e-3, max_pairs=200000)` (2D et 3D, GIL relâché) | `brep2_pr01_intersect_curves.md` ; News.md:125, News.md:69 |
| internes `intersect_detail` : `refine`, `project` (17 échantillons), `local_foot` (6 pas), `sine`, `Seed`, `extent`, `apart`, `between`, `project_on_way` | `curves.h:69-255` | — | indirect | — | — | `project` est appelé par `gbs-brep` (classify, section, split, coincident) |

### Intersection courbe-surface (`gbs/intersect/curve_surface.h`, 644 l., `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `struct CurveSurfaceHit<T>` (`t`, `u`, `v`, `p`, `tangent`), `struct CurveSurfacePortion<T>` (`ta`, `tb`, `ua`, `va`, `ub`, `vb`), `struct CurveSurfaceResult<T>` (`hits`, `portions`, `complete`) | `curve_surface.h:42`, `:51`, `:57` | — | `tests_intersect_curve_surface.cpp` | `test_curves` | `gbs.intersect.CurveSurfaceHit`, `CurveSurfacePortion`, `CurveSurfaceResult` | — |
| `intersect(c, a, b, s, box, o)` et `intersect(c, s, o)` : croisements et portions de la courbe posées sur la surface ; 3D | `curve_surface.h:348`, `:639` | formes fermées (droite contre plan, cylindre, cône, sphère : équation du second degré ; tore : quartique ; cercle ou ellipse contre plan : équation trigonométrique), sinon subdivision et Gauss-Newton sur (t, u, v) (en-tête `:7-12`) | « lines_and_primitives », « curves_on_surfaces », « circles_and_planes », « bsplines », « lying_curves_on_tilted_surfaces », « tangent_and_grazing_contacts », « lines_far_from_the_origin », « closed_forms_within_tolerance », « crossings_at_range_ends », « crossings_near_poles », « closed_curve_crossing_at_start », « poles_apexes_and_nappes » | `test_intersect.py::test_curves`, `::test_none_refused` | `gbs.intersect.curve_surface(curve, surface, range=None, box=None, tol=1e-6, angular_tol=1e-3, max_pairs=200000)` | `brep2_pr02_curve_surface.md` ; News.md:124, News.md:71 |
| internes `intersect_detail` : `in_box` (marge 1e-10), `refine_cs`, `project_on_surface` (grille 5 × 5), `singular_at`, `refine_cs_restart`, `as_line`, `box_turn`, `push_turns`, `closed_form` | `curve_surface.h:64-333` | — | indirect | — | — | `project_on_surface` et `in_box` appelés par `gbs-brep` |

### Formes fermées surface-surface (`gbs/intersect/analytic_surfaces.h`, 504 l., `gbs::intersect_detail`)

Tout l'en-tête est interne (`intersect_detail`). Une ligne de synthèse par brique.

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `Carrier`, `AnalyticIntersection`, `analytic_intersection(s1, s2, tol, region)` : courbes porteuses (droites, cercles, ellipses), points de contact, coïncidence ; `nullopt` si la paire n'a pas de forme fermée | `analytic_surfaces.h:39`, `:46`, `:406` | méthode des méridiennes pour les paires coaxiales (en-tête `:8-10`), conique du plan pour plan contre cylindre ou cône (`plane_quadric`, `:295`) | `tests_intersect_surfaces.cpp` : « planes », « plane_and_cylinder », « plane_sphere_cone », « coaxial », « spheres_tori_cylinders », « spindle_torus_and_double_cone », « planes_through_cone_apex », « tangent_within_tolerance », « near_parallel », « planes_at_a_small_angle », « far_plane_origin » | `test_intersect.py::test_surfaces` | via `gbs.intersect.surfaces` | `brep2_pr03_analytic.md` § 3.2 ; News.md:123, News.md:73 |
| `Region`, `axis_gap`, `Meridian`, `meet`, `has_axis`, `meridian`, `common_axis`, `full_circle`, `line`, `plane_quadric`, `unit`, `orthogonal`, `frame_of`, `foot` | `analytic_surfaces.h:54-397` | — | indirect ; `frame_of`, `unit` utilisés par `tests_intersect_marching.cpp:32` | — | — | — |

### Intersection surface-surface (`gbs/intersect/surface_surface.h`, 795 l. ; `gbs/intersect/intersection_curve.h`, 55 l. ; `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `struct PCurveFit<T>` (`pcurve`, `deviation`, `exact`) | `intersection_curve.h:16` | — | indirect | — | — | utilisé par `gbs-brep/pcurve.h`, `sew.h`, `coincident.h` (`brep2b_pr06_exact_restriction.md` § 2) |
| `struct IntersectionCurve<T>` (`curve`, `a`, `b`, `pc1`, `pc2`, `deviation`, `exact`, `closed`, `tangent`, `branch_spans`) | `intersection_curve.h:25` | — | `tests_intersect_surfaces.cpp`, `tests_intersect_marching.cpp` | `test_surfaces` | `gbs.intersect.IntersectionCurve` | — |
| `struct SurfaceSurfaceHit<T>` (`u1`, `v1`, `u2`, `v2`, `p`), `struct SurfaceSurfaceResult<T>` (`curves`, `points`, `coincident`, `singular`, `complete`) | `intersection_curve.h:39`, `:46` | — | idem | `test_surfaces` | `gbs.intersect.SurfaceSurfaceHit`, `SurfaceSurfaceResult` | — |
| `intersect(s1, box1, s2, box2, o)` et `intersect(s1, s2, o)` : courbes 3D avec une pcurve sur chaque surface au même paramètre, points de contact, coïncidence ; formes fermées pour les paires de primitives, cheminement sinon | `surface_surface.h:715`, `:791` | formes fermées puis cheminement (« marching », en-tête `:7-13`) | `tests_intersect_surfaces.cpp` (17 cas), `tests_intersect_marching.cpp` (24 cas) | `test_intersect.py::test_surfaces`, `::test_none_refused` | `gbs.intersect.surfaces(s1, s2, box1=None, box2=None, tol=1e-6, angular_tol=1e-3, max_pairs=200000, closed_forms=True)` | `brep_palier2.md` § 2.5-2.7 ; `brep2_pr03_analytic.md` ; `brep2_pr04_marching.md` |
| `coincident(ElementarySurface s1, box1, s2, box2, tol)` : deux primitives posées l'une sur l'autre à `tol` près (rayon de confusion) | `surface_surface.h:691` | — | `tests_intersect_surfaces.cpp` : « coincident_within_a_distance » | — | — | `brep2b_pr15_confusion_radius.md` § 5.1 ; appelé par `gbs-brep/section.h` |
| internes `intersect_detail` : `primitive_uv`, `periodic`, `clip_line`, `clip_ellipse`, `PrimitiveFit`, `fit_primitive_pcurve` (16 échantillons, jusqu'à 4096, 1000 points de contrôle, cible tol/10), `primitive_pcurve`, `coordinate_roots`, `singular_points`, `RestrictionSpan`, `Restriction`, `inside_intervals`, `restricted`, `common_region`, `facing_gap` | `surface_surface.h:39-679` | — | « short_parts », « restriction_torus_cone », « circle_near_pole », « long_ellipse », « pcurve_deviation_at_the_ends » | — | — | `primitive_pcurve`, `primitive_uv`, `periodic`, `restricted` appelés par `gbs-brep` |

### Cheminement surface-surface (`gbs/intersect/marching.h`, 1905 l., `gbs::intersect_detail`)

Tout l'en-tête est interne ; l'entrée publique est `intersect(s1, box1, s2, box2, o)`. Dépendance : Eigen (`JacobiSVD`, `fullPivLu`).

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `marching(s1, b1, s2, b2, o)` : départs par subdivision des deux surfaces en carreaux plats, cheminement, contacts, courbes | `marching.h:1604` | cheminement prédiction-correction (en-tête `:6-45`) | `tests_intersect_marching.cpp` : « against_closed_forms », « crossed_cylinders », « plane_cuts », « free_surfaces », « singular_points_and_limits », « start_on_a_border », « small_loop_any_parametrization », « close_parallel_faces », « far_from_the_origin », « small_circles » | `test_surfaces` (`closed_forms=False`) | via `gbs.intersect.surfaces(..., closed_forms=False)` | `brep2_pr04_marching.md` ; News.md:122, News.md:75 |
| `class Marcher<T>` : `local`, `rates`, `within`, `passes_start`, `hermite_sag`, `sine`, `tangent`, `correct` (Newton sans contrainte, dans le plan normal au pas, ou à paramètre fixé), `land`, `touch`, `crosses`, `predict`, `step_over`, `march`, `between`, `snap`, `settled`, `rounding` ; `enum End {boundary, closed, singular, capped, parted}` | `marching.h:119-851` | prédiction le long de n1 × n2 ; correction par Newton ; SVD tronquée (seuils 1e-6 et 1e-8, `:322`, `:359`) ; élimination de Gauss à pivot partiel (`solve`, `:72`) | « thin_loop », « closing_near_an_extremum », « closing_on_a_step_end », « narrow_detour », « close_parallel_curves », « piece_beyond_a_seam », « landing_across_an_apex », « branch_points_on_a_seam », « through_poles », « along_a_border » | `test_surfaces` (Steinmetz : 4 `branch_spans`) | — | `brep2b_pr03`, `pr05`, `pr09`, `pr10` |
| `class TangentMarcher<T>` : `form_difference` (II1 - II2), `direction`, `correct` (5 équations, 4 inconnues), `isolated_contact`, `at_pole`, `land`, `march`, `parting` (`enum Beyond`), `between` | `marching.h:866-1408` | secondes formes fondamentales ; moindres carrés par SVD (commentaire `:854-863`) | « tangent_along_a_curve », « tangency_limits », « tangent_sleeve_perturbed », « isolated_contacts » | — | — | `brep2b_pr11`, `pr13`, `brep4_pr01bis_point_contacts.md` |
| `SSPoint`, `on_branch`, `bound_sags`, `branch_curve` (cubiques interpolées en longueur de corde, densifiées jusqu'à tol/2, 16 tours), `TangentBranch`, `tangent_branch` | `marching.h:111`, `:1416`, `:1434`, `:1460`, `:1542`, `:1559` | interpolation cubique (`gbs/bscinterp.h`) | indirect | — | — | `brep2_pr04_marching.md` § 3.3 |

---

### Notes de conception : ce que chacune apporte à la géométrie

Notes de base :

- `nlopt_removal.md` : formulation commune (minimiser |r|²/2 dans une boîte), itération de Newton, amorçage par subdivision, bilan chiffré (§ 9). Touche `projection.h`, `extrema.h`, `bscanalysis.h`.
- `nlopt_pr01_extrema.md` : extrema par Newton, vraie distance, minimum global par séparation et évaluation (§ 2.8). Touche `newton_*`, `global_*`, `project_point_*`, `closest_*`, `Box::distance`, `SurfacePiece::centre/normal`, `closest_on_chords`.
- `nlopt_pr02_analysis.md` : `curvature`, `max_curvature_pos`, `compute_rolling_ball`, `closest_curve`. La description de la boule roulante (§ 2.2) ne correspond plus au code (voir Points d'attention).
- `nlopt_pr03_removal.md` : retrait des paramètres `solver` et `n_bracket` (courbes), pièges d'arité en Python (`gbs_bind_extrema_removed`).
- `brep_palier2.md` § 2 : contrat des résultats (toutes les solutions sur des plages bornées, drapeaux `complete`, `singular`, `coincident`), boîtes, cas dégénérés.
- `brep2_pr01_intersect_curves.md` : `Box`, `CurvePieces`, `intersect` courbe-courbe en dimension quelconque, critère tangence ou recouvrement (§ 3.3), revue (§ 7).
- `brep2_pr02_curve_surface.md` : formes fermées droite ou conique contre primitive, `polynomial_roots`, `SurfacePieces`, `segment_overlaps`.
- `brep2_pr03_analytic.md` : table des paires traitées (§ 3.2), restriction aux boîtes (§ 3.3), pcurves (§ 3.4).
- `brep2_pr04_marching.md` : départs par subdivision, cheminement, courbes ; arrêt au seam au lieu de l'espace déroulé (§ 4).

Palier 2 bis (une ligne par note qui touche `gbs/intersect`) :

| Note | Apport à la géométrie | Fonctions de `gbs/intersect` touchées |
|---|---|---|
| `brep2b_pr01_contacts.md` | Topologique (contacts tangents dans les booléens). Aucun algorithme de `gbs/intersect` modifié. | — |
| `brep2b_pr02_edge_on_face.md` | Topologique (arêtes posées sur une face). | — |
| `brep2b_pr03_branch_points.md` | Le cheminement franchit un point de branchement (Steinmetz, Viviani) au lieu de s'arrêter `singular` ; SVD tronquée pour la pose à paramètre fixé ; départs triés du mieux au moins bien conditionné. | `Marcher::step_over`, `predict`, `correct` (branche `fixed`), `march` ; `IntersectionCurve::branch_spans` |
| `brep2b_pr04_poles.md` | Pcurves des formes fermées à travers un pôle de sphère ou un sommet de cône : angle extrapolé des échantillons voisins. | `primitive_pcurve` / `fit_primitive_pcurve` (`unwrap`) |
| `brep2b_pr05_coincident_nurbs.md` | Courbes le long du bord d'une surface B-spline : pôles des pcurves ramenés dans le rectangle, paramètres remis sur la borne, pose factorisée. | `Marcher::snap`, `Marcher::land`, `branch_curve` (`clamp_poles` de `gbs/bscinterp.h`) |
| `brep2b_pr06_exact_restriction.md` | Restriction exacte des droites, cercles et ellipses aux boîtes de paramètres, sans échantillonnage : racines des coordonnées des pcurves. | `inside_intervals`, `coordinate_roots`, `singular_points`, `PCurveFit` (déplacé dans `intersection_curve.h`) |
| `brep2b_pr07_tangent_tolerances.md` | Décomposition de Bézier en une passe (`bezier_poles`, A5.6) pour les morceaux. | `CurvePieces::bezier_pieces`, `SurfacePieces::bezier_pieces` |
| `brep2b_pr08_exact_plane_pcurves.md` | Pcurves exactes sur un plan : dans `gbs-brep/pcurve.h`, hors `gbs/intersect`. | — |
| `brep2b_pr09_marching_along_borders.md` | Cheminement le long d'un bord : un point prédit au-delà d'une borne d'un arrondi est corrigé au lieu d'être rendu tel quel. | `Marcher::correct`, `Marcher::snap`, `Marcher::margin` |
| `brep2b_pr10_tangent_landing.md` | Pose sur une borne que la courbe ne fait que toucher : le contact est l'extremum du paramètre le long de la courbe. | `Marcher::land`, `Marcher::touch`, `Marcher::crosses` |
| `brep2b_pr11_tangent_curves.md` | Tangence le long d'une courbe sans forme fermée : système du pied et des normales parallèles (rang 3), direction par II1 - II2. | `TangentMarcher` (`form_difference`, `direction`, `correct`, `march`), `tangent_branch`, `IntersectionCurve::tangent` |
| `brep2b_pr12_tangency_ending_in_a_face.md` | Test seulement (refus d'une tangence qui cesse dans une face). | — |
| `brep2b_pr13_tangency_parting.md` | Fin d'une tangence à l'intérieur d'une face : bout libre si les surfaces s'écartent, singulier si elles se croisent. | `TangentMarcher::parting`, `Marcher::End::parted` |
| `brep2b_pr14_partial_coincidence.md` | Coïncidence partielle (dans `gbs-brep/partial.h`) ; correction du cheminement trouvée en chemin (§ 4). | `marching.h` (détail au § 4 de la note, non relu ligne à ligne) |
| `brep2b_pr15_confusion_radius.md` | Coïncidence de deux primitives décidée à un rayon de confusion ; écart des pcurves mesuré aux extrémités. | `coincident`, `common_region`, `facing_gap`, `fit_primitive_pcurve` |

Hors de la liste demandée mais dans le périmètre : `brep4_pr01bis_point_contacts.md` (contacts isolés entre B-splines : `TangentMarcher::isolated_contact`, `at_pole`, `definite`, `reach` ; News.md:31).

---

### Concepts et invariants

- **Plages bornées.** Les intersections et les extrema globaux travaillent sur des plages finies. `check_bracket_bounds` lève `std::invalid_argument` pour une courbe non bornée (`Line`) : `extrema.h:25`. Les versions locales (`u0` donné) acceptent une droite non bornée (`test_BSCurve.py::test_line_negative_parameter`).
- **Boîtes de paramètres.** Une boîte de surface est `{u1, u2, v1, v2}` (`surface_pieces.h:33`, `curve_surface.h:336`). Une plage de courbe est `{a, b}`.
- **Vraie distance.** Tous les extrema rendent la distance, pas son carré : commentaire `extrema.h:36`, News.md:131, `tests_extrema.cpp` « true_distance_* ».
- **Tolérance des extrema.** `tol_x` porte sur les paramètres : Newton s'arrête quand chaque pas vaut au plus `max(tol_x², 4 eps) (1 + |x|)` (`projection.h:111`), ou après 100 itérations (`:115`), ou quand f ne décroît plus après 30 demi-pas (`:181`).
- **Ordre des retours.** `extrema_curve_point` → {u, d} ; `extrema_surf_pnt` → {u, v, d} ; `extrema_curve_curve` → {u1, u2, d} ; `extrema_surf_curve` → {u, v, u_c, d} alors que `newton_curve_surface` rend {t, u, v, d} (`extrema.h:175-176`).
- **Garantie du minimum global.** Certaine pour les B-splines (boîte des pôles d'un morceau de Bézier, rationnel ou non, poids positifs) : `projection.h:688-694`, `curve_pieces.h:7-12`. Pour les autres géométries, les boîtes viennent d'échantillons et ne sont pas garanties. Les surfaces hors 3D passent par une grille (`n_bracket`).
- **Pôles homogènes des morceaux.** `CurvePiece::poles` et `SurfacePiece::poles` sont en coordonnées homogènes (w x, w), le poids en dernière composante ; les morceaux échantillonnés portent (x, 1) : `curve_pieces.h:40`, `surface_pieces.h:34`.
- **Dérivées secondes facultatives.** Newton utilise la hessienne complète si `has_second_derivatives()` est vrai, sinon Gauss-Newton : `projection.h:474`, test « no_second_derivatives ». Le cheminement des tangences exige des dérivées secondes (`marching.h:1619`, `:1789`).
- **Options des intersections.** `IntersectOptions` : `tol` = `extrema_tol` = 1e-6 (`gbsconstants.h:113`), `angular_tol` = 1e-3 (sinus), `max_pairs` = 200 000, `closed_forms`, `max_turn` = 0,05 rad (`curves.h:35-42`).
- **Seuils dérivés de `tol`, codés en dur.** `small` = 10 tol (morceaux non redécoupés en dessous) et `gap` = 50 tol pour la fusion des graines (`curves.h:276-277`) ; recouvrement au-delà de dix tolérances (`curves.h:264`) ; planéité à 1e-3 de la corde (courbes, `curves.h:408`) et à 0,02 de la taille (cheminement, `marching.h:1676`) ; pas minimal du cheminement 10 tol, pas maximal 1/10 de la plus petite diagonale (`marching.h:128`, `:658`) ; densification des courbes jusqu'à tol/2 (`marching.h:1518`) ; marge d'arrondi des boîtes 1e-10 (`curve_surface.h:70`).
- **Résultat complet ou non.** `complete` passe à faux quand `max_pairs` est atteint (courbes, courbe-surface, départs du cheminement), quand un cheminement atteint 100 000 pas (`End::capped`), ou quand une pcurve de forme fermée n'atteint pas tol/10 (`surface_surface.h:759`).
- **Un croisement, une fois.** Un croisement est rendu une fois, aux paramètres où les géométries sont les plus proches ; les extrémités des plages sont incluses ; des croisements entre lesquels les courbes restent dans la tolérance forment un seul contact, marqué `tangent` : `curves.h:257-267`, `curve_surface.h:335-346`.
- **Recouvrements.** `CurveOverlap` : t1a < t1b, t2a > t2b si les courbes vont en sens opposés (`curves.h:53`). `CurveSurfacePortion` : ta < tb (`curve_surface.h:49`). Aucun croisement n'est rendu à l'intérieur d'un recouvrement.
- **Courbes d'intersection.** `IntersectionCurve` porte la courbe 3D et deux pcurves sur le même paramètre [a, b] ; `exact` quand les trois représentations sont exactes (formes fermées avec pcurves en segments) ; `deviation` est l'écart maximal mesuré ; `closed` signifie fermée en 3D (`intersection_curve.h:25-35`, `brep2_pr04_marching.md` § 6 point 6).
- **Coutures.** Les paramètres périodiques ne sont pas déroulés : une courbe qui traverse la couture d'une boîte y est coupée, par les formes fermées comme par le cheminement (`marching.h:44-45`, `surface_surface.h:9`).
- **Paramètre des cercles porteurs.** Un cercle d'une paire coaxiale est paramétré par l'angle u de la surface qui porte l'axe : sa pcurve y est un segment (`analytic_surfaces.h:437`, `brep2_pr03_analytic.md` § 3.2).
- **Parallélisme décidé par l'écart.** Deux primitives sont parallèles ou coaxiales quand l'écart que fait cette hypothèse reste sous `tol` sur la région commune des boîtes, pas sous un angle fixe (`analytic_surfaces.h:15-16`).
- **Discrétisation des surfaces.** Ordre de la grille : u d'abord, v à l'extérieur (`bssanalysis.h:16`, `:35`).
- **Normale d'une surface.** Règle de régularité indépendante des unités : |S_u Δu × S_v Δv| > 1e-6 max(|S_u| Δu, |S_v| Δv)² (`bssanalysis.h:51-54`).
- **Signe de la courbure et de l'aire.** Courbure signée positive en tournant à gauche (`bscanalysis.h:762`) ; aire positive pour une chaîne parcourue dans le sens trigonométrique (`bscanalysis.h:1207`).
- **Abscisses normalisées.** `arc_length_distrib_params` exige des abscisses triées dans [0, 1] et u1 < u2 (`invalid_argument`), et lève `length_error` si la fonction d'abscisse n'est pas monotone (`bscanalysis.h:421-442`).
- **Exceptions.** `invalid_argument` (plages non bornées ou inversées, lois invalides, chaîne vide ou ouverte au-delà de `max_gap`, chaîne sans aire) ; `runtime_error` (`length` avec d > 2, boule roulante sans solution) ; `domain_error` (`normal_direction` d'une surface sans normale) ; `out_of_range` (`iCoord >= dim`) ; `length_error` (abscisse non monotone).
- **Parallélisme d'exécution.** Boucles parallèles derrière `GBS_PAR_EXEC` : `abs_curv`, `make_points`, `closest_curve`, `extrema_curve_curve_lst`, `discretize` des surfaces, échantillons des projections (au-delà de `parallel_min_size` = 1000, `gbsconstants.h:91`). Les exceptions sont relancées après la boucle par `transform_rethrow` ou `build_batch` (`bssanalysis.h:35-42`, `nlopt_removal.md` § 9.4 point 6). Les bindings `gbs.intersect.*` relâchent le GIL (`gbsBindBrepOps.cpp:76`).
- **Types.** Gabarits `T` flottant et `dim` ; `curves.h` et `projection.h` en dimension quelconque ; `curve_surface.h`, `surface_surface.h`, `marching.h`, `SurfacePieces` en 3D seulement. Les tests des extrema tournent en `double` et en `float`. Python : `double` seulement.

### Limites connues

- **`max_coordinate` et `min_coordinate`.** Le paramètre `Xi` est inutilisé. `max_coordinate` minimise 1/x² et `min_coordinate` minimise x² : ils cherchent le maximum et le minimum de la valeur absolue de la coordonnée, pas de la coordonnée ; la fonction minimisée par `max_coordinate` est infinie où la coordonnée s'annule. Une version commentée reste dans le fichier (`extrema.h:219-282`). `min_coordinate` et `solve_coordinate` n'ont aucun test.
- **`extrema_curve_curve(Line, Line)`.** Droites parallèles non traitées (`TODO raise if //`, `extrema.h:134`). Le doc-comment annonce un tuple de 4 valeurs, le code en rend 2.
- **`length`.** `d > 2` lève `runtime_error("Not implemented.")` (`bscanalysis.h:170`). Le doc-comment de `d=2` parle de courbure : la valeur rendue est la dérivée de la vitesse.
- **`abs_curv`.** Pas de contrôle d'erreur : n échantillons uniformes, interpolation de degré p. La surcharge sans bornes a `N = 10` par défaut, celle avec bornes `N = 31` (`bscanalysis.h:203`, `:383`).
- **`normal_direction` d'une courbe 3D.** Résultat infini ou NaN où la courbure s'annule (commentaire `bscanalysis.h:795`). `left_normal` rend NaN pour d = 0 (`:753`).
- **`curvature` hors 2D et 3D.** Identité de Lagrange : environ 1e-8 relatif au mieux quand C' et C'' sont presque parallèles (`bscanalysis.h:883-884`).
- **`max_curvature_pos`.** Précision de Brent limitée à la racine de l'epsilon machine relative à la plage (`bscanalysis.h:910`). Sur une courbe qui n'est pas une B-spline, 64 échantillons : un pic plus étroit peut être manqué.
- **`compute_rolling_ball`.** 2D seulement ; tolérances codées en dur (`tol_x` = 1e-6, `tol_a` = 1e-3, `bscanalysis.h:967-968`) ; sur une courbe qui n'est pas une B-spline, un détail plus étroit que les échantillons peut être enjambé (`:952-953`) ; 4 tours de certification au plus (`:1014`).
- **`area_properties`.** La chaîne ne doit pas se recouper (`bscanalysis.h:1351`). Exacte pour une B-spline polynomiale jusqu'au degré 7 ; au-delà et pour les autres courbes, bissection adaptative (profondeur 15).
- **`deviation_based_params` et `refine_params_*_recursive`.** Récursion sans borne de profondeur pour les surfaces (`bssanalysis.h:159`, `:225`) ; `n_max_pts` ne borne que le démarrage du raffinement, pas le nombre final de points (`bscanalysis.h:615`, `bssanalysis.h:197`). Avec n = 1, le calcul `i / (n - 1.0)` donne 0/0 (NaN), sans contrôle.
- **Minimum global.** Non garanti hors B-splines (boîtes échantillonnées) ; `branch_and_bound` s'arrête à 100 000 nœuds et le résultat partiel est rendu sans drapeau (`projection.h:319`, valeur de retour ignorée dans `global_*`). Newton depuis un morceau plat manque le minimum si ce morceau en contient deux (`projection.h:315-316`).
- **Surfaces hors 3D.** `SurfacePieces` n'existe qu'en 3D : les extrema passent par une grille de 30 × 30 (`projection.h:735`, `:823`).
- **Boîtes des géométries échantillonnées.** Non garanties : « wide enough for curves whose curvature does not vary abruptly between samples » (`curve_pieces.h:11-12`, `surface_pieces.h:11`).
- **B-spline non clampée ou discontinue.** `bezier_poles` rend `nullopt` : la courbe ou la surface est alors échantillonnée (`curve_pieces.h:143`, `surface_pieces.h:108`).
- **`polynomial_roots`.** Une racine à une extrémité de [a, b] peut être manquée par l'arrondi : l'appelant teste les extrémités (`polynomial.h:34-35`). Les racines doubles sont rendues à part (`extremes`).
- **Formes fermées courbe-surface.** Droite (`LineCurve` ou B-spline de degré 1 à deux pôles) contre plan, cylindre, cône, sphère, tore ; cercle ou ellipse contre plan. Toute autre paire passe par la subdivision (`curve_surface.h:7-12`).
- **Formes fermées surface-surface.** Paraboles, hyperboles, cylindres gauches, tore coupé obliquement : pas de forme fermée, cheminement (`analytic_surfaces.h:13`, `:372`).
- **Cercles des formes fermées sur un plan.** Pcurve interpolée, pas exacte (`brep_palier2bis.md` § 12.5).
- **Croisements rasants de la restriction.** Extrémités à l'écart des pcurves divisé par l'angle (`brep_palier2bis.md` § 12.5).
- **Cheminement : coutures.** Pas d'espace déroulé : une courbe est coupée à chaque couture (`marching.h:44`).
- **Cheminement : points singuliers.** Un point de branchement est franchi, mais 64 franchissements au plus par branche (`marching.h:667`). Une tangence suivie de deux courbes transverses reste `singular` (`brep_palier2bis.md` § 12.5, `marching.h:1319`). Un contact dégénéré (II1 - II2 ni défini ni de rang 1) reste `singular` (`marching.h:1189-1190`).
- **Cheminement : plafonds.** 100 000 pas par branche (`End::capped`, `marching.h:661`), 16 tours de densification (`:1474`), `max_pairs` paires pour les départs.
- **Cheminement : petites boucles.** Les paires ne sont pas redécoupées sous `max(1000 tol, 1e-4 taille)` (`marching.h:1653`) : une boucle plus petite sans départ peut être manquée.
- **`coincident`.** Hors paire de plans, la décision vient des formes fermées sur la région commune et reste « à confirmer là où la région est mince » (`surface_surface.h:687-688`).
- **Code commenté.** `tests_extrema.cpp` garde des appels `gbs::plot` commentés (`:138`, `:180`, `:218`, `:250`, `:285`, `:310`). Aucun test désactivé trouvé dans les fichiers du thème.

### Performances

- **Extrema, avant et après le retrait de NLopt** (`nlopt_removal.md` § 9.2 ; Apple M5 Max, clang 21.1 conda-forge, `-O3`, meilleur de trois passes, `bench/bench_extrema.cpp`, commits `692a956` et `a3dc656`) :

| Cas (requêtes) | avant µs | après µs | gain |
|---|---:|---:|---:|
| point-cercle, global (200) | 9,0 | 4,0 | × 2,3 |
| point-cercle, local (200) | 9,0 | 1,7 | × 5,3 |
| point-B-spline, global (200) | 9,1 | 3,0 | × 3,0 |
| point-sphère, global (200) | 55,4 | 36,2 | × 1,5 |
| point-sphère, local (200) | 88,7 | 2,7 | × 33 |
| point-tore, global (200) | 447 | 24,7 | × 18 |
| cercle-segment, global (200) | 679 | 6,5 | × 104 |
| B-splines, global (20) | 44,1 | 19,1 | × 2,3 |
| sphère-segment, global (20) | 1 192 | 115 | × 10 |
| sphère-segment, local (200) | 645 | 2,9 | × 220 |

  Exactitude après : écart à la distance exacte sous 2e-15 sur toutes les requêtes ; jamais moins bon qu'avant, meilleur sur 19 des 1 640 requêtes. Avant : 17 exceptions sur 20 en sphère-segment global.
- **Grille contre subdivision** (`nlopt_pr01_extrema.md` § 3.2, macOS arm64) : la subdivision coûte 1,2 fois la grille en point-sphère et 2,3 fois en courbe-surface (120,9 µs contre 53,6 µs), mais trouve le minimum global sur 2 requêtes B-spline que la grille manque.
- **Évaluations de la géométrie** (versions locales, `nlopt_removal.md` § 9.2) : 55 → 23 (point-cercle), 547 → 37 (point-sphère), 6 101 → 68 (sphère-segment).
- **Analyse de courbes** (`nlopt_removal.md` § 9.3) : `max_curvature_pos` sur une ellipse 27 µs (23 µs avant, résultat faux) ; sur une B-spline de 300 tronçons 172 µs (6,5 µs avant, pic manqué) ; `compute_rolling_ball` 1,6 µs (deux droites) et 3,0 µs (cercle et droite). Ces chiffres de la boule roulante datent d'avant la réécriture de News.md:91.
- **Compilation** (`nlopt_removal.md` § 9.6) : une unité qui instancie tous les extrema compile 17 % plus lentement (3,9 s contre 3,35 s).
- **Intersections** : pas de banc dédié. Chiffres épars dans les notes et News : courbe-courbe 7 cas, 251 assertions, 50 ms (`brep2_pr01_intersect_curves.md` § 5) ; courbe-surface 6 cas, 407 assertions, 0,3 s (`brep2_pr02_curve_surface.md` § 5) ; formes fermées 5 cas, 14 617 assertions, 60 ms (`brep2_pr03_analytic.md` § 5) ; cercles concentriques à 1,5 tol terminés en moins de 0,02 s jusqu'à R = 1000 (News.md:69). Ces durées datent de l'écriture des notes.
- **`integrate_kronrod`** : une plage de 1e-8 prenait 2 031 585 évaluations avant la correction (`tests_bscanalysis.cpp:144`, News.md:70).
- **`bench/REPORT.md` et `bench/bench_arc_length_derivatives.cpp`** : portent sur les dérivées par rapport à l'abscisse curviligne (`d_dm`, `d_dm2`, `d_dmu`, `d_dmv` de `gbs/bscurve.h` et `bssurf.h`), pas sur `bscanalysis.h`. Relève du thème de l'évaluation.
- **`bench/COMPARE_AUDIT.md` et `bench/results_compare_occt.txt`** : aucun chiffre sur les extrema, la longueur ou les intersections (évaluation, interpolation, approximation, insertion de nœuds seulement).

### Exemples et illustrations existants

- `ReadMe.md:11-12` : image `img/curve_surface_intersection.png` (« Example of curve-surface intersection »). L'image date de l'ancienne API (extrema) ; à vérifier contre `gbs.intersect.curve_surface`.
- `ReadMe.md:75` : `hits = gbs.intersect.surfaces(surface_1, surface_2)` ; `ReadMe.md:78` : phrase sur les formes fermées et le cheminement.
- `python/tests/test_intersect.py::test_curves` et `::test_surfaces` : exemples Python courts et complets (segments croisés, droite et cylindre, plan et cylindre avec vérification des pcurves, cylindres de Steinmetz avec 4 `branch_spans`).
- `tests_intersect_curves.cpp` « circles_and_lines » et « review_grazing » : croisement, tangence, contact rasant.
- `tests_intersect_curve_surface.cpp` « lines_and_primitives » et « poles_apexes_and_nappes ».
- `tests_intersect_surfaces.cpp` « plane_and_cylinder », « coaxial », « spheres_tori_cylinders ».
- `tests_intersect_marching.cpp` « crossed_cylinders » (Steinmetz), « tangent_along_a_curve », « isolated_contacts », « through_poles ».
- `tests_extrema.cpp` « global_by_subdivision » (la grille manque le minimum, la subdivision le trouve) et « true_distance_PC ».
- `tests_bscanalysis.cpp` « arc_length_distrib_params » (demi-cercle, loi ξ²), « curvature_comb_chain », « area_properties », « compute_rolling_ball_cases », « max_curvature_pos » (appelle `gbs::plot`, `:307`).
- `tests_bssanalysis.cpp` « normal_direction_on_a_sphere_and_at_its_poles ».
- `docs/sources/examples/gbs_examples.py:548-556` (`gbs.length` sur une ligne de cambrure), `:945` (`gbs.intersect.surfaces` d'une surface décalée et d'un plan).
- `python/bsCurveEditor.py:15` (`gbs.length`), `python/vistaplot.py:73` (`gbs.deviation_based_params`).
- Notebooks `docs/sources/theory/` (`continuity.ipynb`, `foils_param.ipynb`, `gordon.ipynb`, `loft.ipynb`) : non ouverts, aucun ne porte sur ce thème d'après son nom.

### Points d'attention pour la doc

- **`abs_curv` n'est pas une courbure.** Le nom vient de « abscisse curviligne ». Le doc-comment C++ dit « Calculate the absolute curvature of a curve » (`bscanalysis.h:191-202`) : faux. La fonction rend u en fonction de s (test « abs_curv » : `f_u(π) = 0,5` sur le cercle unité). Le docstring Python est juste. `curve_length_function` rend l'inverse, s en fonction de u ; son doc-comment et celui de `abs_curv_adaptive` (« as a BSCfunction of curve parametrization ») prêtent à confusion.
- **Faute dans un nom public.** `abs_curv_adaptive_discretzation` (`bscanalysis.h:244`).
- **`gbs.tangential_direction` enregistré deux fois.** La seconde inscription lie `normal_direction` sous le nom `tangential_direction` (`gbsbind.cpp:659-664`). pybind11 essaie les surcharges dans l'ordre : la première (`:559-568`), correcte, répond. Le défaut est latent ; non vérifié à l'exécution.
- **Docstrings de `gbs.length` faux.** « 50 gauss integration points » pour N = 100 (`gbsbind.cpp:446-451`) ; « 10 » pour `length_fast` qui en prend 15 (`:447`, `:490`). Défaut `adaptive=False` en Python contre `true` en C++ : `gbs.length(crv)` est une quadrature de Gauss-Legendre fixe à 100 points, pas le Gauss-Kronrod adaptatif.
- **`n_max_pts` ignoré en Python.** `gbs.discretize_curve` et `gbs.deviation_based_params` acceptent `n_max_pts` mais ne le transmettent pas (`gbsBindDiscretize.h:36-38`, `:46-48`, `:56-58`) ; la valeur C++ par défaut (5000) est la même.
- **Bindings absents.** `curvature`, `signed_curvature`, `max_curvature_pos`, `curvature_comb`, `area_properties`, `closest_curve`, `curve_length_function`, `discretize_with_params`, `tangential_line`, `normal_line`, `dev_from_points`, `extrema_curve_curve_lst`, `deviation_based_u_params`, `deviation_based_v_params`, `coincident`, `Box`, `polynomial_roots`, les `newton_*` et `global_*` avec plage restreinte, `IntersectOptions::max_turn`.
- **`gbs.intersect` est lié dans le fichier du BREP.** `python/gbsBindBrepOps.cpp:82-151` ; la doc géométrie doit le présenter comme un sous-module indépendant.
- **`gbsbind.cpp:26`** : `#include "gbsbindextrema.h" // TODO remove`.
- **Note périmée.** `nlopt_pr02_analysis.md` § 2.2 décrit la boule roulante par changement de signe de l'écart des rayons. Le code actuel minimise rho(q) = |q - p|² / (2 (q - p)·n) (`bscanalysis.h:940-963`, News.md:91). La doc doit suivre le code.
- **Docstring Python de `compute_rolling_ball`.** Dit que le second retour est « the average of the corresponding points on crv1 and crv2 » (`gbsbind.cpp:389`) ; le code rend le centre de la boule.
- **`length(..., d)`.** Le paramètre `d` mélange longueur et dérivées par rapport à u2 ; à documenter avec prudence ou à taire.
- **`extrema_curve_curve(Line, Line)`.** Nom trompeur : c'est une intersection de droites 2D, sans distance rendue.
- **Deux `normal_direction`.** Même nom pour la normale d'une courbe (2D : à gauche ; 3D : normale principale) et d'une surface. En Python, les surcharges se distinguent par le type du premier argument.
- **Deux `discretize`.** Courbes (`bscanalysis.h`) et surfaces (`bssanalysis.h`), noms Python différents (`discretize_curve_unif`, `discretize_curve`, `discretize_surface_unif`).
- **`tests_baseIntersections.cpp` ne relève pas du thème.** Il teste `topology/baseIntersection.h` et `topology/robustPredicates.h` (prédicats `in_circle`, `orient2d`, segment-segment, `in_triangle`) : maillage.
- **`gbs.lattice_intersections`** (`gbsbindmesh.cpp:98`) : maillage, hors thème.
- **Tests manquants.** `solve_coordinate`, `min_coordinate`, `curve_length_function`, `discretize_with_params`, `tangential_direction`, `tangential_line`, `normal_line`, `deviation_based_u_params`, `deviation_based_v_params`, `closest_curve_curve`. En Python : `gbs.length*`, `gbs.abs_curv*`, `gbs.discretize_curve*`, `gbs.make_points`, `gbs.normal_direction` (courbe), `gbs.tangential_direction`, `gbs.*_coordinate`.
- **Figures à produire.**
  1. Projection d'un point sur une B-spline à deux bassins : la grille s'arrête dans le minimum local, la subdivision trouve le global (cas de « global_by_subdivision »), avec les boîtes des morceaux de Bézier examinés.
  2. Morceaux de Bézier d'une courbe, boîtes des pôles et « fat lines », deux niveaux de subdivision.
  3. Courbe-courbe : un croisement franc, une tangence, un recouvrement, avec le profil de distance (parabole contre plateau).
  4. Les paires de formes fermées : méridiennes dans le demi-plan (ρ, h) pour une paire coaxiale, et les cercles obtenus.
  5. Cheminement : départs, prédiction le long de n1 × n2, correction dans le plan normal, pas adapté à la rotation de la tangente ; cylindres de Steinmetz avec les deux points de branchement franchis.
  6. Courbe de Viviani (sphère et cylindre) avec son point double.
  7. Tangence le long d'une courbe (cylindre couché sur un plan B-spline) et contact isolé (sphère sur un plan).
  8. Peigne de courbure d'un profil (`curvature_comb`) et aire avec centre de gravité (`area_properties`).
  9. Boule roulante entre deux courbes 2D (`compute_rolling_ball`), cas d'un contact sur un coin.
  10. Répartition en abscisse curviligne : loi uniforme contre loi ξ² sur un demi-cercle.
  11. Normale d'une surface à un pôle de sphère et au sommet d'un cône (`normal_direction`).
  12. Remplacer ou régénérer `img/curve_surface_intersection.png` avec `gbs.intersect.curve_surface`.

### Frontière avec la doc BREP : qui appelle quoi dans `gbs-brep/`

| En-tête `gbs-brep` | Fonctions du thème appelées | Source |
|---|---|---|
| `classify.h` | `intersect` (courbe-courbe 2D, courbe-surface), `CurvePieces`, `intersect_detail::project`, `primitive_uv`, `project_on_surface` | `classify.h:20-23`, `:264`, `:343`, `:347` |
| `section.h` | `intersect` (surface-surface, courbe-courbe), `coincident`, `IntersectionCurve`, `SurfaceSurfaceResult`, `intersect_detail::project`, `project_on_surface` | `section.h:24`, `:165`, `:193`, `:242`, `:298` |
| `split.h` | `intersect` (courbes 2D), `intersect_detail::project` (3D et pcurve 2D) | `split.h:252`, `:277` |
| `boolean.h` | `IntersectOptions`, `intersect_detail::primitive_uv`, `project_on_surface` | `boolean.h:147`, `:151` |
| `coincident.h` | `intersect` (courbes), `PCurveFit`, `intersect_detail::primitive_pcurve`, `periodic`, `project` | `coincident.h:27-28`, `:75`, `:100`, `:225`, `:377` |
| `partial.h` | `SurfacePieces`, `intersect_detail::project_on_surface` | `partial.h:38-39`, `:229`, `:261` |
| `pcurve.h` | `PCurveFit`, `extrema_surf_pnt` | `pcurve.h:28-29` |
| `sew.h` | `PCurveFit` | `sew.h:343` |
| `mesh.h` | `CurvePieces`, `intersect_detail::distance_to_segment`, `cartesian` | `mesh.h:32`, `:90`, `:247`, `:313`, `:771` |
| `fillet.h` | `intersect` (surface-surface), `IntersectionCurve`, `newton_point_curve`, `extrema_curve_point`, `length`, `normal_direction` (surface), `intersect_detail::primitive_pcurve`, `restricted` | `fillet.h:75`, `:81`, `:1124`, `:1341`, `:1347`, `:2632` |
| `blend.h` | `intersect`, `extrema_curve_point`, `length`, `normal_direction` (surface), `intersect_detail::restricted`, `primitive_pcurve` | `blend.h:92`, `:3247`, `:3254` |
| `thick.h` | `intersect` (surface-surface), `IntersectionCurve`, `extrema_curve_point`, `extrema_surf_pnt`, `normal_direction` (surface), `intersect_detail::restricted`, `primitive_pcurve` | `thick.h:49-50`, `:883`, `:888-889` |
| `offset.h` | `gbs/bssanalysis.h` (inclusion) | `offset.h:21` |
| `radius_law.h` | abscisse curviligne (loi en `BSCfunction` de la longueur d'arc, commentaire `radius_law.h:7-10`) ; appel direct de `length` non confirmé | grep |

Le BREP dépend donc de fonctions du namespace `intersect_detail` (`project`, `project_on_surface`, `primitive_uv`, `primitive_pcurve`, `periodic`, `restricted`, `distance_to_segment`, `cartesian`). La doc géométrie doit décrire ces briques même si elles sont internes, pour que la doc BREP y renvoie.

Appelants dans le noyau géométrique (hors thème, pour les renvois) : `gbs/bscapprox.h`, `bsctools.h`, `bssbuild.h` (`extrema_curve_curve` pour le loft guidé, `:237`, `:398`), `bsstools.h`, `curveoffset.h`, `offsets.h`, `movingframe.h`, `gbs-mesh/tfi.h`, `gbs-mesh/mshedge.h`, `gbs-render/vtkcurvesrender.h`.

## Thème E : Maillage, entrées-sorties géométriques, rendu, pont OCCT, CUDA

Ce fragment couvre les modules périphériques du noyau de courbes et surfaces : `gbs-mesh/` et `inc/topology/` (E1), `gbs-io/` hors STEP de topologie (E2), `gbs-render/` et les aides Python de tracé (E3), `gbs-occt/` (E4), `gbs-cuda/` (E5). Le noyau BREP n'est cité que comme appelant.

Convention des tableaux : les tests C++ sont écrits `TEST(suite, cas)` (macro de `doctest_gtest.hpp`) ; ils sont cités « suite.cas ». « — » veut dire absent.

Ce qui est installé (règles `install()`), valable pour tout le thème :

- `INSTALL_HEADERS` (`CMakeLists.txt:41-67`) copie les `*.h`, `*.hpp`, `*.ixx`, `*.cppm` d'un dossier vers `include/gbs/<dossier>`, sans les sous-dossiers `tests`, `python`, `build*`. Il est appelé pour `gbs` et `inc` (`CMakeLists.txt:139-140`), `gbs-io` (`gbs-io/CMakeLists.txt:3`), `gbs-mesh` (`gbs-mesh/CMakeLists.txt:3`), `gbs-render` (`gbs-render/CMakeLists.txt:36`), `gbs-occt` (`gbs-occt/CMakeLists.txt:20`), `gbs-brep`, `tools`.
- `inc/topology/*.h` est donc installé sous `include/gbs/inc/topology/`, et la cible `gbs` exporte `include/gbs/inc` comme dossier d'inclusion (`CMakeLists.txt:177-182`) : on écrit `#include <topology/tessellations.h>`.
- `gbs-cuda/` n'a aucune règle d'installation (`gbs-cuda/CMakeLists.txt`, 4 lignes), et son en-tête `.cuh` ne correspond à aucun motif de `INSTALL_HEADERS`.
- Bibliothèques compilées et exportées : `gbs-render` (cible `render`, `gbs-render/CMakeLists.txt:30-35`) et `gbs-occt` (cible `occt`, `gbs-occt/CMakeLists.txt:15-19`). Tout le reste est en en-têtes seuls.

---

## Thème E1 : Maillage (`gbs-mesh/`, `inc/topology/`)

Trois ensembles sans lien de code entre eux : (a) le maillage structuré par interpolation transfinie et son lissage (`tfi.h`, `smoothing.h`, `mshedge.h`), seul exposé en Python ; (b) la triangulation de Delaunay contrainte indexée `cdt.h`, écrite pour le maillage des faces du BREP mais sans dépendance au BREP ; (c) l'ancien mailleur en demi-arêtes de `inc/topology/`, C++ seul, qui ne sert plus qu'à ses tests et fournit les prédicats exacts à `cdt.h`.

### Relation entre `gbs-mesh/halfedgemesh.h` et `inc/topology/`

- `gbs-mesh/halfedgemesh.h` (63 l.) et `gbs-mesh/types.h` (36 l.) sont une **ébauche CUDA abandonnée** : structures `HalfEdge`, `HalfEdgeVertex`, `HalfEdgeFace`, `HalfEdgeMesh` non gabarits, à membres références, en `float` (`types.h:20`, `using Real = float`), sans aucune fonction (le reste du fichier est en commentaire, `halfedgemesh.h:41-61`). Seul inclusion : `gbs-mesh/tests/tests_halthedgemesh.cu`, dont les deux tests ont un corps entièrement commenté et qui n'est compilé qu'avec `GBS_USE_CUDA` (`gbs-mesh/tests/CMakeLists.txt:5-7`).
- `inc/topology/halfEdgeMeshData.h` et suivants sont le **mailleur en demi-arêtes réel** : gabarits `HalfEdge<T,dim>`, `HalfEdgeVertex<T,dim>`, `HalfEdgeFace<T,dim>` liés par `std::shared_ptr`, avec éditeurs, requêtes, Bowyer-Watson, récupération d'arêtes, critères de qualité et rendu VTK.
- Les deux déclarent `gbs::HalfEdge`, `gbs::HalfEdgeFace`, `gbs::HalfEdgeVertex`, `gbs::HalfEdgeMesh` (non gabarit d'un côté, gabarit de l'autre) : **les deux en-têtes ne peuvent pas être inclus dans la même unité de traduction**. `types.h:28-34` fait aussi `using namespace std;` (ou `thrust`) dans `gbs`.
- `inc/topology/halfEdgeMesh.h` (55 l.) déclare un `HalfEdgeMesh<T,dim>` dont `makeFace` a un corps commenté et rend `true` (`halfEdgeMesh.h:29-53`) ; aucun fichier ne l'inclut.
- `gbs-mesh/tests/tests_halfedgemesh_host.cpp` (319 l.) ne teste **ni l'un ni l'autre** : il définit ses propres structures locales (`tests_halfedgemesh_host.cpp:17-55`) et n'inclut que `gbs/bscbuild.h` et `gbs-render/vtkGbsRender.h`. Il tourne en CI (commit 17fe0e6, 2026-06-15).
- Le nouveau code de triangulation est `gbs-mesh/cdt.h`, qui dit pourquoi il ne reprend pas les demi-arêtes (`cdt.h:24-26`) : pointeurs partagés, insertion qui visite toutes les faces (6,8 s contre 0,05 s pour 20 000 points), version contrainte sans trous ni contraintes intérieures.

### `gbs-mesh/tfi.h` (804 l., `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `build_tfi_blend_function_with_derivatives<T,P>(ksi_i)` et variante `<T,P,slope_control>` : fonctions de mélange α_i^n, interpolations de 0/1 aux stations `ksi_i` avec dérivées nulles jusqu'à l'ordre P (ou P−1+slope_control) | `tfi.h:18`, `tfi.h:43` | interpolation transfinie (nommée en commentaire, `tfi.h:11-12`) | tests_mesh.tfi_blend_functions | — | — | — |
| `build_tfi_blend_function(ksi_i, slope_control)` : mélange d'ordre 0 ; sans contrôle de pente : degré 1 pour 2 stations, degré 2 sinon | `tfi.h:70` | — | tests_mesh.tfi_blend_functions | — | — | — |
| `msh_curves_set_sizes` (4 surcharges : `u` commun ou une liste `u_lst` par courbe ; pas `dm` ou nombre total `n`) : nombre de points par tronçon | `tfi.h:160`, `209`, `263`, `297` | — | tests_mesh.msh_curves_set_sizes | — | — | — |
| `msh_curves_set<T,dim,P>(crv_lst, nui, u)` et `(crv_lst, nui, u_lst)` : points (et P−1 dérivées) de chaque courbe, `nui[k]` points sur le tronçon k | `tfi.h:333`, `386` | — | tests_mesh.msh_curves_set, msh_curves_set_non_compatible_knots | — | `gbs.msh_curves_set` (2D, P=1, surcharge `u_lst` seule, `gbsbindmesh.cpp:108`) | — |
| `check_curve_lattice(iso_ksi, iso_eth, ksi_i, eth_j, tol)` : les courbes des deux familles se croisent aux paramètres donnés | `tfi.h:461` | — | — | — | — | — |
| `msh_curves_lattice<T,dim,P,Q>` (2 surcharges : stations communes + surface optionnelle ; stations par courbe) : rend `(X_ksi, X_eth, X_ksi_eth, ksi, eth)` | `tfi.h:483`, `536` | — | tests_mesh.msh_curves_lattice_non_compatible_knots, ..._final | `test_mesh.py::test_msh_curves_lattice` | `gbs.msh_curves_lattice` (dim 1, 2, 3 pour la 1re ; dim 2, 3 pour la 2de ; P=Q=1, `gbsbindmesh.cpp:13-93`) | — |
| `tfi_mesh_2d<T,dim,P,Q,slope_ctrl>(X_ksi, X_eth, X_ksi_eth, ksi_i, eth_j, ksi, eth)` : somme U + V − UV, en parallèle sur i | `tfi.h:595` | interpolation transfinie (déduit pour la formule U + V − UV, non citée) | tests_mesh.tfi_mesh_2d_* | `test_mesh.py::test_msh_curves_lattice` | `gbs.tfi_mesh` (dim 1, 2, 3 ; P=Q=1, **slope_ctrl=true**, `gbsbindmesh.cpp:139-171`) | — |
| `tfi_mesh_2d(iso_ksi, iso_eth, ksi_i, eth_j, n_ksi, n_eth, p_srf)` et variante à stations par courbe : rend `(pts, ni, nj, n_iso_ksi, n_iso_eth)` | `tfi.h:675`, `699` | — | tests_mesh.tfi_mesh_2d_no_hard_vtx_opt | — | — | — |
| `lattice_intersections(iso_ksi, iso_eth, tol)` : paramètres des croisements des courbes extrêmes par `extrema_curve_curve` ; lève si distance > tol | `tfi.h:729` | — | tests_mesh.lattice_contact_threshold | — | `gbs.lattice_intersections` (2D seul, `gbsbindmesh.cpp:95`) | News.md l. 131 (distance, plus son carré) |
| `tfi_mesh_2d(iso_ksi, iso_eth, n_ksi, n_eth, tol)` : treillis de courbes sans stations données | `tfi.h:766` | — | (via les précédents) | — | `gbs.tfi_mesh` (2D, 3D, `gbsbindmesh.cpp:115-137`) | — |
| `tfi_mesh_2d(p_srf, ksi_i, eth_j, n_ksi, n_eth)` : maillage d'une surface par ses isoparamétriques (`CurveOnSurface` de segments UV) | `tfi.h:788` | — | tests_mesh.tfi_mesh_2d_srf_opt | `test_mesh.py::test_mesh_surface` | `gbs.tfi_mesh` (surface 2D, 3D, `gbsbindmesh.cpp:172-187`) | — |
| `project_points_on_surface(srf, pts, tol_projection=1e-6)` : remplace chaque point par sa projection (`extrema_surf_pnt`), en place | `tfi.h:660` | — | — | `test_mesh.py::test_mesh_surface` (appel sans assertion) | `gbs.project_points` (3D, `gbsbindmesh.cpp:217`) | voir Points d'attention |
| `plus(...)` (8 surcharges) : aides internes de `std::reduce` sur les longueurs | `tfi.h:103-147` | — | — | — | — | internes de fait, mais dans `gbs` |

### `gbs-mesh/smoothing.h` (84 l., `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `elliptic_structured_smoothing(pts, nj, i1, i2, j1, j2, n_it, tol=1e-4)` : balayages de Jacobi (deux tampons) des nœuds intérieurs du bloc `[i1,i2]×[j1,j2]` d'une grille 2D ; rend `(itérations, correction max)` | `smoothing.h:13` | lissage elliptique (nom de la fonction) ; coefficients a, b, c de type Winslow (déduit, non cité) | tests_mesh.elliptic_structured_smoothing_parallel_bit_exact, ..._converges | `test_smoothing.py::test_elliptic_structured_smoothing_honours_n_it_and_tol` | `gbs.elliptic_structured_smoothing` : rend **la liste de points lissée**, pas `(it, err)` (`gbsbindmesh.cpp:189-204`) | News.md l. 207 et 224 ; `bench/PARALLEL_AUDIT.md` (#90) |

### `gbs-mesh/mshedge.h` (92 l., `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `msh_edge<T,dim>` : points répartis sur une courbe reparamétrée par l'abscisse curviligne (`abs_curv`), selon une loi `BSCfunction` ; `set_n_points`, `update_law(h1, h2)`, `update_law(h1, h2, a1, a2)` (tailles de première maille et raisons aux deux bouts), `compute_pnts`, `points` | `mshedge.h:8-91` | — | tests_mesh.msh_ed ; tests_io.meridian_channel_ed_msh | — | — | — |

### `gbs-mesh/cdt.h` (729 l., `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `ConstrainedDelaunay<T>(box)` : triangulation couvrant la boîte `{x1, x2, y1, y2}` par un super-triangle 20 fois plus grand | `cdt.h:54` | — | tests_mesh_cdt (8 cas) | — | — | `brep3_pr02_cdt.md` § 2 |
| `insert(p) -> index` : insertion incrémentale ; un point à moins de `eps` d'un sommet est ce sommet ; un point sur une arête contrainte la coupe | `cdt.h:70` | Bowyer-Watson (`cdt.h:7`) | delaunay_of_random_points, grid, errors_and_float | — | — | § 2 |
| `constrain(a, b)` : arête imposée, coupée aux sommets qu'elle traverse | `cdt.h:87` | retournements de Sloan (`cdt.h:12`) | constraints, inner_constraints_and_nesting | — | — | § 2, § 3 |
| `remove_outside()` : retire les triangles hors domaine par parité des contraintes traversées (trous compris) ; plus d'insertion ensuite | `cdt.h:101` | — | domains | — | — | § 2 |
| `place(p, near) -> Place {outside, inside, encroaching}` : où tombe un point ; `encroaching` : dans le cercle diamétral d'une arête contrainte | `cdt.h:133` | critère de Ruppert (`cdt.h:129`) | domain_before_removal | — | — | — |
| `domain()`, `triangles()`, `points()`, `point_at(i)`, `size()`, `has_triangle(a,b,c)`, `constrained(a,b)`, `valid()` | `cdt.h:163-237` | — | tous | — | — | — |
| internes : `locate` (marche), `bowyer_watson`, `flip`, `walk`, `constrain_internal`, `classify` | `cdt.h:300-727` | — | — | — | — | — |

Appelant BREP : `gbs-brep/mesh.h:550-676` (triangulation d'une face dans son espace de paramètres mis à l'échelle, raffinement par circumcentres avec `place`). **Géométrie pure** : toute la classe (points du plan, indices) ; rien dans `cdt.h` n'inclut `gbs-brep`. Ce qui relève du BREP (mise à l'échelle par |S_u|, |S_v|, déflexion, coutures) est dans `gbs-brep/mesh.h`.

### `inc/topology/robustPredicates.h` (475 l., `gbs`, `gbs::robust_predicates`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `orient2d(pa, pb, pc)` : signe exact du déterminant d'orientation (> 0 : sens direct) | `robustPredicates.h:331` | Shewchuk, prédicats adaptatifs (`robustPredicates.h:5-8`) | base_intersections.orient2d_robust_exact ; halfEdgeMesh.is_inside_robust_degenerate | — | — | News.md l. 190, 222 (#48, #109) |
| `incircle(pa, pb, pc, pd)` : signe exact (> 0 : d dans le cercle de a, b, c en sens direct) ; filtre flottant puis expansions | `robustPredicates.h:440` | Shewchuk (`robustPredicates.h:435`) | tests_mesh_cdt.exact_incircle | — | — | `brep3_pr02_cdt.md` § 2 |
| `robust_predicates::` : `constants<T>`, `two_sum`, `two_product`, `split`, `fast_expansion_sum_zeroelim`, `scale_expansion_zeroelim`, `expansion_sum`, `expansion_product`, `exact_difference`, `orient2d_adapt` | `robustPredicates.h:38-430` | Shewchuk / Dekker / Knuth (`robustPredicates.h:68`) | indirect | — | — | — |

### `inc/topology/baseGeom.h` (268 l.) et `baseIntersection.h` (287 l., `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `orient_2d` (2 surcharges), `are_ccw` : orientation en flottant simple (non robuste) | `baseGeom.h:10`, `24`, `44` | — | indirect | — | — | — |
| `tri_area` (2 surcharges), `perimeter`, `incenter`, `circle_center`, `sphere_center`, `getCoordsMinMax` | `baseGeom.h:61-198` | — | — | — | — | — |
| `surface_triangle_deviation(srf, uv1, uv2, uv3)` : norme de l'écart entre normale du triangle et normale de la surface au centre | `baseGeom.h:201` | — | — | — | — | — |
| `computeUV(a, b, c, p)` : coordonnées barycentriques ; lève `std::runtime_error` si sommets alignés | `baseGeom.h:234` | — | — | — | — | — |
| `in_triangle`, `triangle_barycentric_coordinates`, `in_triangle_barycentric` | `baseIntersection.h:21`, `55`, `94` | — | base_intersections.in_triangle, in_triangle_barycentric | — | — | — |
| `in_circle` (2 surcharges) : déterminant en flottant simple | `baseIntersection.h:125`, `153` | — | base_intersections.in_circle | — | — | — |
| `seg_seg_strict_intersection(a,b,c,d, tol=1e-10)`, `on_segment(a,b,p, tol=1e-10)`, `seg_D_strict_end_intersection`, `seg_H_strict_end_intersection` | `baseIntersection.h:178`, `208`, `239`, `279` | — | base_intersections.seg_seg_strict_intersection | — | — | — |

### `inc/topology/halfEdgeMeshData.h` (460 l.), `halfEdgeMeshEditors.h` (604 l.), `halfEdgeMeshGetters.h` (682 l.), `halfEdgeMeshGeomTests.h` (283 l.), `halfEdgeMeshSmoothing.h` (18 l.) (`gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `HalfEdgeVertex<T,dim>`, `HalfEdgeFace<T,dim>`, `HalfEdge<T,dim>` : sommet (coordonnées, une demi-arête), face (une demi-arête), demi-arête (sommet, face, suivante, précédente, opposée) | `halfEdgeMeshData.h:26`, `39`, `51` | structure en demi-arêtes | HalfEdgeMeshDataTest.MakeSharedHEdgeVertices | — | — | — |
| fabriques `make_shared_h_vertex`, `make_shared_h_edge` (2), `make_shared_h_vertices`, `make_shared_h_edges`, `make_HalfEdges`, `make_loop`, `make_shared_h_face` (2) | `halfEdgeMeshData.h:74-269` | — | HalfEdgeMeshDataFaceTest.MakeLoopAndSharedHFace | — | — | — |
| `HalfEdgeFaceEdgeIterator`, `CyclicHalfEdgeFaceEdgeRange`, `CyclicHalfEdgeFaceEdgeView` : parcours des demi-arêtes d'une face | `halfEdgeMeshData.h:281`, `380`, `425` | — | HalfEdgeFaceEdgeIteratorTest (3 cas) | — | — | — |
| éditeurs : `add_face` (2), `associate`, `flip`, `make_opposite`, `link_edges`, `chain_edges`, `add_vertex` (2), `repairVertexEdges`, `remove_faces`, `takeClosedLoops`, `eraseFace`, `takeExternalFaces`, `takeInternalFaces`, `reverseBoundary`, `splitHalfEdge`, `add_noise` | `halfEdgeMeshEditors.h:16-546` | — | halfEdgeMesh.add_vertex, split_edge | — | — | — |
| requêtes : `getFaceEdge`, `getTriangleEdges`, `getFaceEdges`, `getFaceVertices`, `getTriangleVertices`, `getFaceCoords`, `getTriangleCoords`, `getCommonEdge(s)`, `getPreviousFace`, `getNextFace`, `getFacesAttachedToVertex`, `findHalfEdge`, `getNeighboringFaces`, `getNeighboringVertices`, `getFacesBoundary`, `getOrientedFacesBoundaries`, `getOrientedFacesBoundary`, `getVerticesMapFromFaces`, `getVerticesVectorFromFaces`, `getEdgesMap`, `getEdgePoint`, `getEncompassingMesh`, `edge_midpoint`, `edge_direction`, `edge_sq_length` (2) | `halfEdgeMeshGetters.h:20-676` | — | halfEdgeMesh.getVertexMainLoop, getFacesAttachedToVertex | — | — | — |
| tests géométriques : `in_circle(pt, face)` (2), `is_ccw`, `is_inside(xy, boucle, tol=1e-10)`, `is_locally_delaunay`, `are_face_ccw`, `are_edges_2d_ccw`, `areFacesEdgesIntersect`, `is_centroid_inside_boundary`, `is_boundary` | `halfEdgeMeshGeomTests.h:15-268` | — | halfEdgeMesh.is_inside_boundary, is_inside_robust_degenerate | — | — | — |
| `laplacian_smoothing(faces_lst, h_v)` : déplace un sommet au barycentre de ses voisins | `halfEdgeMeshSmoothing.h:7` | lissage laplacien (nom) | — | — | — | — |

### `inc/topology/tessellations.h` (744 l.), `edgeRecovery.h` (185 l.), `halfEdgeMeshQuality.h` (638 l.), `halfEdgeMeshRender.h` (391 l.) (`gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `meshSurfaceBoundary(srf, nu=5, nv=5, deviation=0.01)` : points UV du contour du rectangle de paramètres, espacés par déviation | `tessellations.h:38` | — | halfEdgeMesh.delaunay2d_mesh_surface | — | — | — |
| `boyerWatson(h_f_lst, xy, tol)` : insertion d'un point ; cavité par connexité, validée en étoile par `orient2d` exact ; `tol` inutilisé | `tessellations.h:127` | Bowyer-Watson (`tessellations.h:103`) | halfEdgeMesh.add_delaunay_point, add_delaunay_points | — | — | News.md l. 222 (#48) |
| `delaunay2DBoyerWatson` (3 surcharges : nuage ; contour + intérieur ; vecteur de points) | `tessellations.h:259`, `287`, `305` | Bowyer-Watson | halfEdgeMesh.delaunay2d_mesh_cloud, ..._unlucky, delaunay2d_non_convex_boundary, delaunay2d_inner_boundary(2) | — | — | — |
| `delaunay2DConstrained(outer, holes, tol)` et `(outer, tol)` : polygone direct, trous, arêtes récupérées, remplissage par diffusion | `tessellations.h:330`, `441` | Anglada / Sloan (`tessellations.h:315`) | halfEdgeMesh.delaunay2DConstrained_square, _L_shape, _non_convex_boundary, _square_with_square_hole, _plus_shape | — | — | — |
| `recoverEdge(faces_lst, v_p, v_q, tol=1e-10)` : rétablit une arête par retournements ; `nullptr` en cas d'échec | `edgeRecovery.h:32` | Anglada / Sloan (`edgeRecovery.h:18`) | via delaunay2DConstrained_* | — | — | — |
| `delaunay2DBoyerWatsonSurfaceMeshRefine`, `delaunay2DBoyerWatsonMeshRefine` (2), `delaunay2DBoyerWatsonSurfaceBase`, `delaunay2DBoyerWatsonSurfaceMesh` : raffinement en insérant le point de pire critère, `max_inner_points=500` | `tessellations.h:459`, `509`, `570`, `589`, `624` | — | halfEdgeMesh.delaunay2d_mesh_surface, delaunay2d_mesh_face | — | — | — |
| `delaunay2DBoyerWatsonAddInnerBound`, `...AddOuterBound` | `tessellations.h:640`, `660` | — | halfEdgeMesh.delaunay2d_inner_boundary | — | — | — |
| `base_delaunay2d_mesh(vertices_cloud)` : Delaunay par force brute, marqué `// TODO remove` | `tessellations.h:671-672` | — | — | — | — | à ne pas documenter |
| critères (foncteurs rendant `(valeur, point UV à insérer)`) : `DistanceMeshSurface`, `DistanceMeshSurface2`, `DistanceMeshSurface3`, `DeviationMeshSurface`, `DeviationMeshSurface2`, `MaxEdgeSizeSurface`, `MaxEdgeSize`, `TriangleShapeEdgeSplit`, `TriangleShape`, `TriangleShape2` ; `getTriangle2dMeshArea`, `getTriangle2dMeshAreaPar`, `sum_area` | `halfEdgeMeshQuality.h:17-576` | — | halfEdgeMesh.delaunay2d_mesh_surface, delaunay2d_mesh_face | — | — | — |
| rendu VTK : `make_polydata_from_faces` (3), `make_polydata_from_edges_loop`, `faces_mesh_actor`, `surface_mesh_actor` (2), `boundary_mesh_actor`, `generate_*` | `halfEdgeMeshRender.h:33-378` | — | utilisé sous `PLOT_ON` dans tests_halfedgemesh | — | — | dépend de VTK |

### Concepts et invariants

- **Indexation des grilles structurées** : `pts[j + nj*i]`, j le plus rapide (`tfi.h:652`, `smoothing.h:22`). `make_structuredgrid(pts, ni, nj)` lit `pts[i + ni*j]`, i le plus rapide (`vtkgridrender.h:38-43`) : il faut lui passer d'abord la dimension rapide, comme le fait `test_mesh.py:63` (`dims[0] = len(X_ksi)`).
- **TFI** : `ksi_i`, `eth_j` sont les stations « dures » (positions des courbes de l'autre famille) ; `P`, `Q` le nombre de dérivées transverses portées par les courbes (1 = positions seules). Les bornes de toutes les courbes d'une famille doivent être égales, sinon `std::invalid_argument("Curves must have the same bounds.")` (`tfi.h:345`).
- **Exceptions TFI** : `std::invalid_argument` (pas de courbe, tailles incohérentes, treillis non en contact avec la distance, `tfi.h:217-229`, `393-406`, `557`, `744`), `std::out_of_range` (`tfi.h:340`, `398`).
- **Tolérances** : `tol_projection = 1e-6` (`tfi.h:660`) ; lissage `tol = 1e-4` sur la somme |dx| + |dy| maximale (`smoothing.h:13`, `59`) ; `delaunay_tol<T> = 1e-10` (`gbs/gbsconstants.h:119`) ; `1e-10` en dur dans `baseIntersection.h:184`, `213`, `245`, `284` et `edgeRecovery.h:36`.
- **Parallélisme** : TFI en `GBS_PAR_EXEC` sur i (`tfi.h:616`) ; lissage parallèle par rangée au-dessus de `parallel_min_size` nœuds intérieurs, résultat identique bit pour bit au séquentiel (`smoothing.h:24-28`, `66`, test « parallel_bit_exact »). Le cœur de Delaunay reste séquentiel par choix (`bench/PARALLEL_AUDIT.md:43-45`, `301`).
- **`ConstrainedDelaunay`** : `T` flottant ; indices `std::uint32_t`, `none = max` (`cdt.h:50-51`) ; triangles en sens direct ; indices des points dans l'ordre d'insertion ; `eps` = 1000 ε(T) × (taille + position de la boîte), pour la fusion des points seulement (`cdt.h:58-59`) ; `std::invalid_argument` (point non fini ou hors super-triangle, `cdt.h:73`, `352`), `std::runtime_error` (contraintes croisées, récupération sans fin, `cdt.h:628-698`), `std::logic_error` (insertion après `remove_outside`, `cdt.h:338`).
- **Prédicats exacts** : `#pragma STDC FP_CONTRACT OFF` autour de l'en-tête (GCC, Clang) ; ils supposent IEEE-754 arrondi au plus près sans FMA (`robustPredicates.h:21-28`). `/fp:fast` de MSVC les casse (option `GBS_MSVC_FAST_MATH`, `CMakeLists.txt:25`, News.md l. 190).
- **Demi-arêtes** : `face` est à gauche de la demi-arête ; une demi-arête de bord a `opposite == nullptr` (`halfEdgeMeshData.h:53-57`). Les faces sont tenues dans des conteneurs externes (`std::list<std::shared_ptr<HalfEdgeFace>>`), pas dans un objet maillage.
- **Sûreté des threads** : aucune structure n'est protégée ; `ConstrainedDelaunay::place` et `domain` ne sont pas `const` (ils classent et déplacent le point de départ de la marche, `cdt.h:133-170`).

### Limites connues

- Python n'expose que `P = Q = 1` (positions seules) et `slope_ctrl = true` ; pas de `float` ; `lattice_intersections` et `msh_curves_set` en 2D seulement ; `msh_edge`, `check_curve_lattice`, `msh_curves_set_sizes`, `ConstrainedDelaunay` et tout `inc/topology` ne sont pas exposés (`python/gbsbindmesh.cpp`).
- `msh_edge::compute_pnts` écrit dans `m_pts`, qui n'est dimensionné que par `set_n_points` : l'appeler avant, sinon comportement indéfini (`mshedge.h:42-46`, `74-76`). Le paramètre `execution` est inutilisé, la boucle est séquentielle (`mshedge.h:78`).
- `elliptic_structured_smoothing` : 2D seulement (`points_vector<T,2>`), pas de terme de contrôle (pas de resserrement), bords fixes (`smoothing.h:13`).
- `ConstrainedDelaunay` : marche de localisation en √n par point en ordre aléatoire (un million de points : 42 s) ; pas de tri de Hilbert (`brep3_pr02_cdt.md` § 4 et § 5.3). Sans contour contraint, une arête de l'enveloppe convexe peut manquer (§ 5.2). Une contrainte qui en croise une autre est refusée, pas coupée (`cdt.h:628`).
- Demi-arêtes : insertion qui visite toutes les faces (`cdt.h:24-26`) ; `recoverEdge` ne gère pas un sommet posé sur le segment (`edgeRecovery.h:20-21`) ; le commentaire de `delaunay2DConstrained` dit encore « Holes [...] are not handled in this first cut » (`tessellations.h:321`) alors que la signature prend `holes` et qu'un test les couvre (delaunay2DConstrained_square_with_square_hole).
- `halfEdgeMesh.h::makeFace` est vide (`halfEdgeMesh.h:29-53`) ; `base_delaunay2d_mesh` est marqué à retirer (`tessellations.h:671`).
- `gbs-mesh/halfedgemesh.h` + `types.h` : inutilisables (voir plus haut).

### Performances

- `ConstrainedDelaunay` (Release, ordre aléatoire) : 10 000 points en 0,03 s, 100 000 en 0,43 s, une contrainte à travers un million de points en 1,7 ms, un million de points en 42 s (`brep3_pr02_cdt.md` § 4 ; machine non précisée).
- Demi-arêtes contre `cdt.h` : 6,8 s contre 0,05 s pour 20 000 points (`cdt.h:25-26`, `brep3_pr02_cdt.md` § 4.1).
- Lissage elliptique parallèle : 5x à 10 000 et 16x à 1 000 000 nœuds intérieurs, 64 cœurs (News.md l. 207, #90).
- TFI : aucun chiffre trouvé.

### Exemples et illustrations existants

- `python/tests/test_mesh.py::test_msh_curves_lattice` : treillis de 3 + 2 courbes 2D, `msh_curves_lattice` puis `tfi_mesh`, tracé de la grille et des courbes. Bon exemple de doc.
- `python/tests/test_mesh.py::test_mesh_surface` : `tfi_mesh(srf, [0, .33, .66, 1], [...], 30, 30)` sur une surface 3D.
- `python/tests/test_smoothing.py` : grille déformée puis lissée (`distorted_grid`).
- `tests/tests_oi.cpp` : tests_io.meridian_channel_msh, _msh2, _msh3 (canal méridien lu en JSON puis maillé en TFI).
- `tests/tests_mesh_cdt.cpp` : domains (L concave, carré troué), inner_constraints_and_nesting (île dans un trou).
- `docs/sources/examples/meshing.ipynb` et `gallery.py::mesh_rows` : maillages du BREP (hors périmètre, mais ils illustrent `cdt.h` par ricochet).
- Aucune image de `img/` ne montre un maillage.

### Points d'attention pour la doc

- **`gbs.project_points(srf, pts)` ne fait rien d'observable en Python** (déduit du code, non exécuté) : la fonction C++ modifie `pts` en place et rend `void` (`tfi.h:660`), et le binding la passe telle quelle (`gbsbindmesh.cpp:217-223`) alors que `pybind11/stl.h` copie la liste Python. `test_mesh.py:103` l'appelle sans assertion. À corriger ou à ne pas documenter.
- `gbs.elliptic_structured_smoothing` rend les points ; le C++ rend `(it, err)` et modifie en place. L'information de convergence est perdue en Python.
- Fautes dans les noms publics : `boyerWatson`, `delaunay2DBoyerWatson*` (Bowyer), `tests_halthedgemesh.cu`. Noms incohérents : `tfi_mesh_2d` en C++, `tfi_mesh` en Python ; `project_points_on_surface` contre `project_points` ; `ksi`/`eth` pour ξ/η.
- Deux API de Delaunay contrainte coexistent (`ConstrainedDelaunay` et `delaunay2DConstrained`) : la doc devrait présenter la première et dire que la seconde est héritée.
- `orient_2d` (flottant simple, `baseGeom.h`) et `orient2d` (exact, `robustPredicates.h`), `in_circle` et `incircle` : noms presque identiques, garanties opposées.
- `test_mesh.py` a `plot = True` en dur ; il ne bloque pas parce que `conftest.py` neutralise `render_actors`.
- Figures utiles : (1) treillis de courbes et grille TFI obtenue (scène de `test_msh_curves_lattice`) ; (2) grille avant et après lissage elliptique ; (3) carré troué triangulé par `ConstrainedDelaunay` avec arêtes contraintes en gras.

---

## Thème E2 : Entrées-sorties géométriques (`gbs-io/` hors STEP de topologie)

JSON des courbes et surfaces (RapidJSON), lecture de nuages de points en texte, écriture IGES de géométrie (libIGES), OBJ de maillages polygonaux, conversion en NURBS et nettoyage de nœuds pour les exports, utilitaires de fichiers et de format des réels.

### `gbs-io/files.h` (195 l., `gbs`) et `gbs-io/json.h` (98 l., `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `read_text(file) -> optional<string>` : fichier lu d'un bloc ; vide s'il ne peut être lu | `files.h:30` | — | tests_files.read_text | — | — | `base_utilities.md` § 3.1 |
| `read_text_or_throw(file, what)` : idem, lève `filesystem_error` avec la raison du système | `files.h:65` | — | tests_files.parse_file_says_why_a_file_cannot_be_read | — | — | § 3.1 |
| `utf8_string(path)` : chemin pour un message, sur tout système | `files.h:57` | — | — | — | — | § 3.1 |
| `TextError` : erreur d'un texte illisible, `reason()` | `files.h:81` | — | tests_files.json_syntax_error_says_where_and_why | — | — | § 3.1 |
| `write_text_atomic(file, text)` : fichier temporaire dans le même dossier puis renommage | `files.h:158` | — | tests_files.write_text_atomic_* (4 cas) | — | — | § 3.1, § 4.2, § 4.3 |
| `JsonError` : `offset`, `line`, `column`, `reason()` | `json.h:34` | — | tests_files.json_syntax_error_says_where_and_why | — | — | § 3.2 |
| `parse_json(text, document, source)` : nombres en pleine précision (`kParseFullPrecisionFlag`) ; un octet NUL est une erreur | `json.h:56` | — | tests_files.json_file_round_trip_is_exact | — | — | § 3.2 |
| `parse_file(path, document)` | `json.h:82` | — | tests_files.curve_file_round_trip_is_exact ; tests_io.json_bsc | — | — | § 3.2 ; News.md l. 54 |
| `write_js_doc(document, path)` : compact, atomique | `json.h:92` | — | tests_files.json_file_round_trip_is_exact | — | — | § 3.2 |

### `gbs-io/tojson.h` (442 l., `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `enum class entity_type` : codes entiers du champ `"type"` (voir schéma) | `tojson.h:21` | numéros d'entités IGES (« compatible with most iges types », `tojson.h:20`) | — | `test_json.py` | `gbs.entity_type` (`gbsbind.cpp:765-776`) | — |
| `generateUUID()` : UUID aléatoire (Boost) ; aucun appelant dans `gbs-io` | `tojson.h:37` | — | — | — | — | — |
| `make_json(valeur, allocator)` : surcharges pour itérateurs, `shared_ptr`, vecteurs de points, `Line`, `BSCurve`, `BSCurveRational`, `BSCfunction`, `CurveOffset2D`, `CurveOffset3D`, `CurveComposite`, `CurveTrimmed`, `CurveOnSurface`, `SurfaceOfRevolution`, `BSSurface`, `BSSurfaceRational` | `tojson.h:43-442` | — | tests_tojson (9 cas : bsCurve, bsCurveRoundTrip, bsSurfaceRoundTrip, bsCurveRational, bsSurface, BSSurfaceRational, BSSurfaceOfRevolution, CurveOnSurface, Curve2dOffset) | — | `__repr__` des classes (`python/repr.h:5`, `build_rep`) : la chaîne rendue est ce JSON | — |
| `make_json(const Curve<T,dim>*, allocator)` et `make_json(const Surface<T,dim>*, allocator)` : aiguillage par `dynamic_cast` ; rend une valeur JSON `null` pour un type non reconnu | `tojson.h:276`, `303`, `399`, `414` | — | tests_tojson.CurveOnSurface | — | — | — |

### `gbs-io/fromjson.h` (491 l.) et `fromjson2.h` (18 l., `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `get_val<T>` (double, float, int, size_t, string), `make_vec<T>`, `make_array<T,dim>`, `make_ax2<T,dim>`, `make_point_vec<T,dim>`, `make_constraints_vec<T,dim,nc>` : lecture typée ; `std::invalid_argument` si le type JSON ne convient pas | `fromjson.h:29-180` | — | tests_io.json_bsc | — | — | — |
| `bscurve_direct<T,dim>(a)` : `BSCurve` depuis le nouveau format (type 125) ou l'ancien (`"bscurve"`) | `fromjson.h:186` | — | tests_io.json_bsc ; tests_tojson.bsCurveRoundTrip | — | — | — |
| `bssurface_direct<T,dim>(a)` : `BSSurface` (type 127) | `fromjson.h:208` | — | tests_tojson.bsSurfaceRoundTrip | — | — | — |
| `bscurve_interp_cn<T,dim>(a)` : interpolation Cn de `points` (ancien format) | `fromjson.h:227` | — | tests_io.json_bsc (déduit du fichier `crv_bs.json`) | — | — | — |
| `bscurve_interp<T,dim>(a)` et `(a, u)` : interpolation sous contraintes (1 ou 2 rangs : points, tangentes) | `fromjson.h:254`, `353` | — | tests_io.meridian_channel et suivants | — | — | — |
| `make_bscurve<T,dim>(a)` et `(a, u)`, `make_bssurface<T,dim>(a)` : aiguillage sur `"type"` | `fromjson.h:302`, `382`, `337` | — | tests_io.* ; tests_tojson.*RoundTrip | — | — | — |
| `make_curve<T,dim>(val) -> shared_ptr<Curve>` : types 125, 126, 142 | `fromjson.h:399` | — | tests_tojson.CurveOnSurface (déduit) | — | — | — |
| `make_surface<T,dim>(val)` : types 127, 128 ; `make_surface<T>(val)` (3D) : type 120 en plus | `fromjson.h:436`, `471` | — | tests_tojson.BSSurfaceOfRevolution | — | — | — |
| `print_js_obj_content(obj)` : débogage, `printf` | `fromjson.h:23` | — | — | — | — | — |
| `bscurve_direct_mults<T,dim>(a)` : doublon de la branche « type 125 » de `bscurve_direct`, avec `assert` | `fromjson2.h:6` | — | tests_io.bscurve_direct_mults | — | — | doublon |

### Schéma JSON (tiré du code et de `tests/in/`)

Format courant, écrit par `make_json` : un objet par entité, `"type"` entier, `"dim"` entier.

| `type` | Entité | Champs écrits (`tojson.h`) | Relu par (`fromjson.h`) |
|---|---|---|---|
| 25 | `BSCfunction` | `curve` (une entité 125 de dim 1) | non |
| 110 | `Line` | `dim`, `p1`, `p2` (les deux tableaux rendus par `getAx()`) | non |
| 120 | `SurfaceOfRevolution` | `dim`, `axis2` (3 tableaux), `theta1`, `theta2`, `curve` (2D) | `make_surface<T>` (3D) |
| 125 | `BSCurve` | `degree`, `dim`, `knots` (distincts), `mults`, `poles` | `bscurve_direct`, `make_bscurve`, `make_curve` |
| 126 | `BSCurveRational` | idem + `weights` ; `poles` **projetés** (cartésiens, `polesProjected()`) | `make_curve` |
| 127 | `BSSurface` | `degreeU`, `degreeV`, `dim`, `knotsU`, `multsU`, `knotsV`, `multsV`, `poles` | `bssurface_direct`, `make_bssurface`, `make_surface` |
| 128 | `BSSurfaceRational` | idem + `weights` ; pôles cartésiens | `make_surface` (via `add_weights_coord`) |
| 136 | `CurveTrimmed` | `dim`, `curve`, `u1`, `u2` | non |
| 137 | `CurveComposite` | `dim`, `curves` (tableau) | non |
| 138 | `Curve2dOffset` | `dim`, `curve`, `function` (entité 25) ; en 3D aussi `direction` | non |
| 142 | `CurveOnSurface` | `dim`, `curve2d`, `surface` | `make_curve` |

Ancien format (chaînes), lu seulement, celui de `tests/in/crv_bs.json` et `tests/in/test_channel_solve_*.json` :

- `"type": "bscurve"` : `deg`, `knots` **plats**, `poles`, `name` libre (`fromjson.h:198-203`).
- `"type": "bscurve_interp_cn"` : `deg`, `points`, et `params` ou `param_calc_mode` (nom d'un `KnotsCalcMode`, lu par `magic_enum`) (`fromjson.h:227-251`).
- `"type": "bscurve_interp"` : `constraints` = tableau de 1 ou 2 rangs (rang 0 les points, rang 1 les dérivées premières, un élément par point), `param_calc_mode` (`"CHORD_LENGTH"`, ... ou `"SPECIFIED"` avec `params`) (`fromjson.h:254-300`).
- Aucun schéma de document : les fichiers de test rangent les entités sous des clés libres (`"1d_entities"`, `"2d_entities"`, `"curves"`, `"mean_lines"`, `"hub_curves"`, ...), que le code appelant parcourt lui-même.
- `python/tests/in/prop3.json` range chaque entité **comme une chaîne JSON** dans l'objet (le test fait `json.loads(data['s1'])`, `test_json.py:68`).

### `gbs-io/fromtext.h` (106 l.), `print.h` (107 l.), `real_format.h` (174 l.)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `bscurve_approx_from_points<T,dim>(fname, p, mode=CHORD_LENGTH, n_skip_line=0, split_char=' ')` : lit un fichier de points (une ligne par point), approxime en degré p ; `std::runtime_error` si fichier absent ou format faux | `fromtext.h:47`, `102` | — | utilisé par tests_curves, tests_bssbuild, tests_transform, tests_bssurf, tests_bssurftools (fichiers `tests/in/*.dat`) | — (utilisé par les notebooks `gordon.ipynb`, `continuity.ipynb`, non exécutés par les tests) | `gbs.bscurve2d_approx_from_points`, `gbs.bscurve3d_approx_from_points` (nom construit, `gbsbindapprox.h:235`) | — |
| `split(s, c, v)` : découpe une chaîne | `fromtext.h:9` | — | — | — | — | nom générique dans `gbs` |
| `print(...)` : surcharges d'affichage sur la sortie standard (réel, point, paire, vecteurs, `BSCurve`) | `print.h:16-95` | — | — | — | — | débogage |
| `io::append_real(out, x)`, `io::format_real(x)` : forme décimale la plus courte qui se relit exactement, point décimal quelle que soit la locale ; surcharge `float` | `real_format.h:32`, `54`, `74` | `std::to_chars` (déduit des inclusions) | tests_io_obj.round_trip_exact, whatever_the_locale | — | — | `io_obj_polygon_mesh.md` § 3 |
| `io::parse_real(s, out) -> std::errc` : lecture d'un réel décimal indépendante de la locale, `float` ou `double` | `real_format.h:123` | — | tests_io_obj.faults_named_by_their_line | — | — | § 3, § 6.4 |

### `gbs-io/iges.h` (184 l., `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `add_geom(BSCurveGeneral, model, name)` : entité IGES 126 | `iges.h:64` | — | tests_io.iges_curves, iges_rational_and_2d_poles | — | via `IgesWriter` | News.md l. 150 |
| `add_geom(BSSurfaceGeneral, model, name)` : entité 128 | `iges.h:72` | — | tests_io.iges_surfaces | — | via `IgesWriter` | — |
| `add_geom(crv3d, ax, v1, v2, model, name)` : entité 120 (révolution) avec axe 110 et génératrice 126 | `iges.h:80` | — | tests_io.iges_surfaces (déduit) | — | — | — |
| `add_geom(SurfaceOfRevolution, model, name)` : génératrice 2D placée en 3D ; approximée si elle n'est pas une `BSCurve<T,2>` | `iges.h:97` | — | tests_io.iges_surfaces (déduit) | — | via `IgesWriter` | — |
| `IgesWriter<T>` : `add_geometry` (9 surcharges : `BSCurve`, `BSCurveRational`, `BSSurface`, `BSSurfaceRational` en 2D et 3D, `SurfaceOfRevolution`), `write(file_name, f_overwrite=true)`, `model()` | `iges.h:134-181` | — | tests_io.iges_* ; aller-retour OCCT : tests_iges_writer_occt (3 cas) | `test_BSCurve.py::test_methods` (l. 137) ; `test_step.py` (l. 178) | `gbs.IgesWriter` : `add_geometry` (9 surcharges), `write`, plus `add_brep` (BREP) (`gbsbind.cpp:676-754`) | — |
| `iges_detail::set_126`, `set_128` : pôles cartésiens + poids, z = 0 en 2D, facteur d'échelle | `iges.h:21`, `42` | — | tests_io.iges_rational_and_2d_poles | — | — | — |

`gbs-io/iges_brep.h` (338 l.) : export IGES des faces du BREP en surfaces restreintes (144/142/102), hors périmètre.

### `gbs-io/obj.h` (434 l., `gbs::io`) et `mesh_writer.h` (151 l., `gbs::io`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `Polygons` : polygones à plat (`indices`, `offsets`), `size`, `operator[]` (span), `push_back`, itération | `obj.h:70-140` | — | io_obj.polygons | — | (listes de listes côté Python) | `io_obj_polygon_mesh.md` § 2 |
| `PolygonMesh<T>` : `vertices`, `faces`, `lines`, `points` ; `T` = `float` ou `double` (`obj_real`) | `obj.h:144` | — | io_obj.a_modeller_file | `test_brep_mesh.py::test_polygon_mesh_obj` | `gbs.brep.PolygonMesh` (double ; attributs = copies, `gbsBindBrepOps.cpp:626-646`) | § 2 |
| `ObjRead<T>` : `mesh`, `skipped` (mots-clés sautés et leur nombre) | `obj.h:156` | — | io_obj.a_modeller_file | idem | tuple `(PolygonMesh, [(mot, n)])` | § 2 |
| `ObjError` : `line`, `reason()` | `obj.h:164` | — | io_obj.faults_named_by_their_line | idem | `gbs.brep.ObjError` (sous-classe de `ValueError`, `line`, `reason`) | § 2 |
| `read_obj<T>(text, source)`, `read_obj_file<T>(path)` | `obj.h:232`, `353` | — | io_obj (8 cas) | idem | `gbs.brep.read_obj_text`, `gbs.brep.read_obj` | § 3 |
| `write_obj(PolygonMesh, comment)`, `write_obj_file(PolygonMesh, path, comment)` : coordonnées exactes, fichier atomique ; `std::invalid_argument` pour ce que le lecteur refuserait | `obj.h:367`, `429` | — | io_obj.round_trip_exact, files | idem | `gbs.brep.write_obj_text`, `gbs.brep.write_obj` (surcharge) | § 4 |
| `write_stl(brep::Mesh, binary, name)`, `write_obj(brep::Mesh)`, `write_stl_file`, `write_obj_file` : maillage triangulé du BREP | `mesh_writer.h:73`, `113`, `139`, `146` | — | (tests BREP) | (tests BREP) | `gbs.brep.write_stl`, `gbs.brep.write_obj` | BREP |

Ce qui sert à la géométrie seule : `obj.h` en entier (aucune inclusion de `gbs-brep` ; `obj.h:33-35` n'inclut que `gbs/gbslib.h`, `files.h`, `real_format.h`). `mesh_writer.h` inclut `gbs-brep/mesh.h` (`mesh_writer.h:13`) et ne prend que des `brep::Mesh` : BREP seulement. Les bindings des deux sont dans le sous-module `gbs.brep` (`gbsBindBrepOps.cpp`), y compris `PolygonMesh`.

### `gbs-io/to_nurbs.h` (266 l., `gbs::nurbs_export`) et `knot_cleanup.h` (503 l., `gbs::nurbs_export`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `ApproxStats<T>` : compte des approximations, `over_tolerance`, `max_deviation` | `to_nurbs.h:34` | — | tests_step_write_geometry.approximations_within_tolerance | — | — (champs repris dans les rapports d'export BREP) | `step_writer.md` § 3.3 |
| `AnyBSCurve<T,dim>`, `AnyBSSurface<T>` : `std::variant` non rationnel / rationnel | `to_nurbs.h:42`, `44` | — | — | — | — | — |
| `interpolate_within<T,dim>(f, a, b, gap, tol, rep, max_spans=16384)` : B-spline cubique par f(t), intervalles coupés en deux tant que l'écart dépasse tol | `to_nurbs.h:127` | — | indirect | — | — | — |
| `iso_curve(CurveOnSurface, a, b)` : l'isoparamétrique exacte quand la pcurve est un segment iso | `to_nurbs.h:161` | — | tests_step_write_geometry.iso_lines_and_pcurves | — | — | — |
| `to_nurbs(Curve<T,dim>, a, b, tol, rep) -> AnyBSCurve` : copie exacte restreinte pour une B-spline, interpolation cubique sinon ; paramètre conservé | `to_nurbs.h:192` | — | tests_step_write_geometry.curves | — | — | — |
| `to_nurbs(Surface<T,3>, tol, rep) -> AnyBSSurface` : idem sur tout le rectangle (limite 512 par direction) | `to_nurbs.h:214` | — | tests_step_write_geometry.surfaces | — | — | — |
| `KnotCleanupStats<T>` | `knot_cleanup.h:50` | — | tests_knot_cleanup | `test_step.py` (l. 166-171, `report.knot_cleanup`) | `gbs.brep` (`KnotCleanupStats`, `gbsBindBrep.cpp:528`) et `IgesExportReport.knot_cleanup` | `export_knot_cleanup.md` |
| `clean_knots(BSCurveGeneral&, tol, st)` : retire les intervalles de nœuds dont l'image est plus courte que tol | `knot_cleanup.h:396` | retrait de nœud NURBS Book A5.8 (`knot_cleanup.h:21`) | tests_knot_cleanup.curve_span_of_an_ulp_at_the_start, curve_close_interior_knots, long_spans_kept, many_short_spans, unclamped_left_as_it_is | — | — | § 3 |
| `clean_knots(pcurve, surface, tol, st)` : intervalles mesurés sur la surface | `knot_cleanup.h:424` | idem | tests_knot_cleanup.pcurve_on_its_surface | — | — | § 3 |
| `clean_knots(BSSurfaceGeneral&, tol, st)` : selon u puis v | `knot_cleanup.h:471` | idem | tests_knot_cleanup.surface_of_issue_213, rational_surface | — | — | § 3 |
| `knot_detail::` : `distinct`, `clamped`, `pole_distance`, `span_size`, `window`, `deviation`, `remove_from_rows`, `collapse`, `clean_rows`, `surface_rows`, `surface_poles`, `rebuild` | `knot_cleanup.h:59-390` | — | indirect | — | — | — |

Appelants : `gbs-io/iges_brep.h`, `gbs-io/step/geometry_writer.h`. Ces deux en-têtes sont de la géométrie pure (ils n'incluent que `gbs/*.h`, `to_nurbs.h:26-31`, `knot_cleanup.h:45-46`) et sont utilisables seuls en C++ ; **aucune fonction libre Python** ne les expose (le `to_nurbs` Python est la méthode des primitives `ElementaryCurve` / `ElementarySurface`, `gbsBindSurfaces.cpp:113`, `129`, une autre fonction).

### `gbs-io/step/geometry.h` et `geometry_writer.h` : utilisables sans topologie ?

- **Lecture** : `step::GeometryReader` (`geometry.h:1540`) lit une entité par son numéro d'instance dans un `P21File` : `curve<dim>(id)`, `surface(id)`, `point`, `direction`, `frame`. Il rend une *définition* (`CurveDef`, `SurfaceDef`) qu'on convertit avec `to_curve(t1, t2)`, `to_nurbs(t1, t2)`, `to_surface(box)` (`geometry.h:451`, `480`, `940`). Utilisable sans topologie en C++ (c'est ce que fait `tests/tests_step_geometry.cpp`, 21 cas), mais il faut connaître les numéros d'instance et fournir les bornes : ce n'est pas un « lire les courbes d'un fichier ».
- **Écriture** : `step::GeometryWriter` (`geometry_writer.h:56`) a `curve(Curve<T,3>, a, b)`, `curve2d(...)`, `surface(Surface<T,3>)`, `context(unit_mm, uncertainty)` (`geometry_writer.h:231-348`) qui écrivent des entités dans un `P21Writer`. Testé seul (`tests/tests_step_write_geometry.cpp`, 8 cas). Mais aucune fonction n'assemble un fichier STEP de géométrie seule : `write_step` ne prend qu'un `brep::Model` (`step/writer.h:506-548`).
- **Python** : seuls `gbs.brep.read_step`, `read_step_text`, `write_step`, `write_step_text` existent (`gbsBindBrep.cpp:508-628`), tous sur un modèle BREP.
- Conclusion : pas d'API de haut niveau « courbes et surfaces seules » ; la doc de géométrie renvoie à la doc BREP pour STEP. Pour échanger une courbe ou une surface seule, les voies sont JSON (aller-retour partiel) et IGES (écriture seule).

### Concepts et invariants

- **Nœuds** : le JSON courant écrit nœuds distincts + multiplicités (`knots_and_mults(crv.knotsFlats())`, `tojson.h:121`) ; l'ancien format lit des nœuds plats (`fromjson.h:200`). L'IGES reçoit les nœuds plats (`iges.h:36`).
- **Pôles rationnels** : gbs les stocke en coordonnées homogènes (w·x, ..., w), poids en dernière composante (`iges.h:17-18`). Le JSON écrit des pôles cartésiens (`polesProjected()`) et un tableau `weights` séparé (`tojson.h:147-149`) ; l'IGES aussi, avec z = 0 pour le 2D (`iges.h:26-34`, test iges_rational_and_2d_poles).
- **Ordre des pôles de surface** : le tableau `poles` est celui de `srf.poles()`, u le plus rapide (`knot_cleanup.h:357`, « u fastest in `poles` »).
- **Réels exacts** : `write_js_doc` + `parse_json` rendent chaque `double` bit pour bit (`json.h:7-9`, test json_file_round_trip_is_exact) ; `append_real` / `parse_real` de même pour OBJ, STL, STEP, sans dépendre de la locale (`real_format.h:3-6`).
- **Écriture atomique** : JSON et OBJ passent par `write_text_atomic` ; « atomique, pas durable » (pas de `fsync`, `base_utilities.md` § 4.3).
- **Exceptions** : `JsonError` et `ObjError` dérivent de `TextError` (`std::runtime_error`) ; fichiers illisibles : `std::filesystem::filesystem_error` ; mauvais type JSON : `std::invalid_argument` avec, pour message, la signature de la fonction (`fromjson.h:32-164`).
- **OBJ** : indices 32 bits depuis 0 en mémoire, depuis 1 dans le fichier ; au plus 2³² − 1 sommets (`obj.h:178`) ; seuls `v`, `f`, `l`, `p` sont gardés, le reste est sauté et compté (`obj.h:13-25`).
- **Nettoyage de nœuds** : ne s'applique qu'aux vecteurs de nœuds « clamped » (multiplicité p + 1 aux deux bouts) ; les bornes sont conservées ; un retrait qui dépasse `tol` est annulé (`knot_cleanup.h:24-30`). Actif par défaut dans les exports STEP et IGES du BREP (News.md l. 41).
- **Types** : `get_val` n'existe que pour `double`, `float`, `int`, `size_t`, `std::string` (`fromjson.h:36-74`) ; `IgesWriter<T>` convertit en `double` pour libIGES.

### Limites connues

- **Le JSON n'est pas symétrique** : `Line` (110), `BSCfunction` (25), `CurveTrimmed` (136), `CurveComposite` (137), `Curve2dOffset` (138) sont écrits mais aucun lecteur ne les relit (`fromjson.h:401-433` : 125, 126, 142 seulement ; « Unsupported curve type » sinon).
- `make_json(const Curve*)` rend `null` sans erreur pour un type non prévu ; `Line` et `CurveOffset3D` ne sont pas dans l'aiguillage polymorphe (`tojson.h:279-300`), et `SurfaceOfRevolution` y entre seulement en 3D (`tojson.h:414`).
- `CurveOffset3D` est écrit avec le code `Curve2dOffset` (138) (`tojson.h:199`) ; le code 130 (`CurveOffset`) est en commentaire (`tojson.h:29`).
- Pas de lecture JSON côté Python : seul `__repr__` écrit le JSON ; `test_json.py:13-24` reconstruit les objets à la main par `getattr(gbs, f'{entity_type.name}{dim}d')(**champs)`.
- Plusieurs lecteurs vérifient par `assert` (désactivés en Release) et accèdent aux clés sans test d'existence : un champ manquant est un comportement indéfini de RapidJSON, pas une exception (`fromjson.h:198`, `211`, `230` ; `fromjson2.h:9-10`).
- `bscurve_interp` : 1 ou 2 rangs de contraintes ; au-delà, « number of constraints not implemented » (`fromjson.h:297`, `377`).
- `fromjson.h:20` définit `static const char* kTypeNames[]` dans un en-tête (une copie par unité de traduction).
- **IGES** : écriture seule ; aucune lecture IGES dans le dépôt hors tests (le relecteur des tests est OCCT). `add_geom(SurfaceOfRevolution)` approxime la génératrice avec des valeurs en dur (`approx(..., 0.01, 5, CHORD_LENGTH, 1000)`, `iges.h:103`) dès qu'elle n'est pas une `BSCurve<T,2>` : une génératrice rationnelle (arc de cercle exact) est donc approximée. Le nom est posé sur la génératrice, pas sur l'entité 120 (`iges.h:93`). Pas de courbe 1D, pas de `Line`, pas de `CurveOnSurface` hors BREP. Dépend de libIGES (canal conda `ssg-aero`, `ci.yml:152-154`), requis même sans IGES pour le binding (`python/CMakeLists.txt:6`).
- `IgesWriter.write` en Python convertit le chemin en chaîne étroite du système (`gbsbind.cpp:733-735`) : chemins non ASCII à risque sous Windows.
- `bscurve_approx_from_points` : format rigide (un séparateur d'un caractère, `dim` colonnes), messages « Incorrect file format » sans numéro de ligne (`fromtext.h:69-89`).
- `to_nurbs` : limites 16 384 intervalles (courbe) et 512 par direction (surface) ; au-delà l'export continue et compte `over_tolerance` (`to_nurbs.h:11-13`).
- OBJ : `vt`, `vn`, groupes, matériaux et géométrie de forme libre sautés (`io_obj_polygon_mesh.md` § 6.2) ; pas de conversion `PolygonMesh` ↔ `gbs-mesh` (§ 6.1).

### Performances

- Nettoyage de nœuds : 2,1 ms pour une courbe à 499 intervalles courts (595 ms avant), 22 ms pour une surface de 50 rangées à 199 intervalles courts (1,25 s avant), 5 ms pour une surface 200 × 200 pôles sans intervalle court (`export_knot_cleanup.md` § 3, l. 81-84 ; machine non précisée).
- `Polygons` à plat : 16 octets d'indices + 8 de début par quadrangle contre environ 80 avec un vecteur par face (`io_obj_polygon_mesh.md` § 2).
- JSON, IGES, OBJ (débit) : aucun chiffre trouvé.

### Exemples et illustrations existants

- `tests/tests_tojson.cpp` : bsCurveRoundTrip et bsSurfaceRoundTrip (écrire puis relire).
- `tests/tests_files.cpp` : curve_file_round_trip_is_exact.
- `tests/tests_oi.cpp` : iges_curves, iges_surfaces (écriture IGES de bout en bout) ; meridian_channel (lecture JSON ancien format puis construction).
- `tests/in/bscurve_direct_mults.json` : plus petit fichier du format courant ; `tests/in/crv_bs.json` : ancien format.
- `tests/in/*.dat` (profils NACA, Eppler, ...) : entrées de `bscurve_approx_from_points` ; `img/foilApproximation.png` (ReadMe.md l. 6) en est l'illustration.
- `python/tests/test_brep_mesh.py::test_polygon_mesh_obj` : aller-retour OBJ en Python.
- `python/tests/test_json.py::test_from_json_file` : reconstruction d'objets depuis le JSON (à la main).

### Points d'attention pour la doc

- ReadMe.md ne dit rien du JSON, de l'IGES, de l'OBJ ni de la lecture de points ; seul STEP (BREP) y a un exemple (ReadMe.md l. 48-65). News.md les décrit en détail (l. 39, 41, 43, 54, 150).
- Le fichier de tests s'appelle `tests_oi.cpp` (pour « io »).
- `fromjson2.h` est un doublon ; `print.h`, `print_js_obj_content`, `generateUUID` sont des restes de débogage ou d'usage externe.
- `gbs.entity_type.Curve2dOffset` sert aussi au 3D ; `entity_type` n'a pas d'entrée pour toutes les classes de courbes (pas de cercle, d'ellipse, de primitives).
- `write_obj` désigne deux fonctions selon le type du maillage (`PolygonMesh` ou `brep::Mesh`), en C++ comme en Python (`gbs.brep.write_obj` surchargé) ; `PolygonMesh` est rangé dans `gbs.brep` alors qu'il n'a rien du BREP.
- Les attributs de `gbs.brep.PolygonMesh` sont des copies : `mesh.faces.append(f)` ne change rien (dit par la docstring, `gbsBindBrepOps.cpp:627-628`).
- Deux fonctions `to_nurbs` sans rapport (export `nurbs_export::to_nurbs` et méthode des primitives).
- Manque de tests : lecture JSON d'un fichier mal formé au niveau sémantique (clé absente), `make_json` de `CurveComposite` / `CurveTrimmed` / `Line`, `add_geom(SurfaceOfRevolution)` à génératrice rationnelle, `IgesWriter` côté Python au-delà d'un appel.
- Figures utiles : tableau du schéma JSON ci-dessus ; un schéma « quel format lit/écrit quoi » (JSON : lit/écrit partiel ; IGES : écrit ; STEP : via BREP ; OBJ/STL : maillages).

---

## Thème E3 : Rendu et tracé Python (`gbs-render/`, `python/*.py`)

`gbs-render` est une bibliothèque partagée C++ qui fabrique des acteurs VTK à partir de courbes, surfaces, points, grilles et maillages. Côté Python, le module compilé expose `make_actor` et quelques fonctions bloquantes ; trois modules Python purs (`vistaplot`, `plotlyplot`, `vtkplot`) et un éditeur à curseurs (`bsCurveEditor`) complètent.

### `gbs-render/vtkGbsRender.h` (108 l.), `vtkcurvesrender.h` (425 l.) + `.cpp` (154 l.), `vtkSurfaceRender.h` (208 l.), `vtkMeshRender.h` (71 l.), `vtkgridrender.h` (76 l.), `vtkfunctionrender.h` (63 l.) (`gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `plot(args...)` : crée fenêtre, interacteur, repère d'axes, ajoute `make_actor(arg)` pour chaque argument et **lance la boucle d'événements** | `vtkGbsRender.h:52` | — | appelé sous `PLOT_ON` dans les tests | neutralisé par `conftest.py` | `gbs.plot_curves_2d`, `gbs.plot_curves` (listes de `BSCurve` 2D/3D), `gbs.plot_surfaces` (listes de `BSSurface` 2D/3D) (`gbsbindrender.cpp:27-40`) | bloquant |
| `make_actor(shared_ptr<T>)`, `make_actor(vector<shared_ptr<T>>)`, `make_actor(vector<T>)` (assemblage), `make_actor(vtkProp3D*)` | `vtkGbsRender.h:16-43` | — | — | — | — | — |
| `make_actor(Curve<T,dim>, col, np=100, dev=0.01)` : polyligne de `discretize(crv, np, dev)`, épaisseur 3 | `vtkcurvesrender.h:379` | — | — | `test_mesh.py` (appel) | `gbs.make_actor(bsc, col, np=100, dev=0.01)` (2D, 3D) ; `gbs.make_curve3d_actor(crv, col, np, dev=0.01)` (`np` sans défaut) | — |
| `crv_dsp<T,dim,rational>` + `make_actor(crv_dsp)` : options d'affichage d'une B-spline (pôles, polygone, courbure) | `vtkcurvesrender.h:388`, `401` | — | — | — | — | exemple `BSC_option` |
| `make_actor(points_vector, pt_size=5, render_as_sphere=true, col)` : nuage de points | `vtkcurvesrender.h:187` | — | — | `test_mesh.py` | `gbs.make_actor(pts, pt_size, render_as_sphere, col)` (2D, 3D) | — |
| `make_actor(pts, poles)`, `make_ctrl_polygon(poles, col_lines, col_poles)`, `make_curvature(crv, scale=0.1, np=30, log_scale=true)`, `make_lattice_lines`, `make_polyline`, `make_vtkPoint(s)`, `array_from_col` | `vtkcurvesrender.h:48-323` | — | — | — | — | — |
| `make_polyline_`, `StippledLine(actor, pattern, repeat)`, `scale_parts(s, assembly)` : compilés (`GBS_EXPORT`) | `vtkcurvesrender.h:107`, `115`, `125` ; `vtkcurvesrender.cpp` | — | — | — | — | News.md l. 32 |
| `make_actor(Surface<T,dim>, col, n1=30, n2=30)` : grille `discretize(srf, n1, n2)` découpée en triangles | `vtkSurfaceRender.h:122` | — | — | `test_mesh.py::test_mesh_surface` | `gbs.make_actor(srf, col, n1=200, n2=200)` (2D, 3D) ; `gbs.make_surf3d_actor(srf, col, nu=200, nv=200)` | — |
| `make_actor(points_msh, pts_tri, col)`, `make_actor(points_msh, pts_tri, poles, nPolesU)` | `vtkSurfaceRender.h:20`, `83` | — | — | — | — | — |
| `make_polydata(brep::Mesh)`, `make_actor(brep::Mesh, col)` | `vtkMeshRender.h:27`, `61` | — | (tests BREP) | (tests BREP) | `gbs.make_actor(mesh, col)` | BREP |
| `make_structuredgrid(pts, ni, nj)`, `make_structuredgrid_actor` (2), `add_value(grid, name, default)` | `vtkgridrender.h:13-70` | — | tests_mesh (sous `PLOT_ON`) | `test_mesh.py` | `gbs.make_structuredgrid` (2D, 3D, `gbsbindmesh.cpp:207-214`) | News.md l. 32 |
| `plot_basis_funcs(p, u, N_plot)` : graphe VTK des fonctions de base | `vtkfunctionrender.h:18` | — | — | — | — | — |

### Aides Python

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `vistaplot.mesh_curves(crv_lst, npt_min, deviation, npt_max)` : `pv.KochanekSpline` par les points de `gbs.deviation_based_params` | `python/vistaplot.py:51` | — | — | indirect | module `pygbs.vistaplot` | les 3 derniers paramètres sont ignorés |
| `vistaplot.add_curves_to_plotter(crv_lst, plotter, col_lst, def_col, line_width, render_lines_as_tubes, per, axis)` | `vistaplot.py:84` | — | — | `test_json.py`, `test_BSSurface.py` | idem | `per` : copies par rotation |
| `vistaplot.plot_curves(crv_lst, col_lst, def_col, jupyter_backend, per)` : crée un `pv.Plotter`, l'affiche et le rend | `vistaplot.py:106` | — | — | — | idem | News.md l. 25 |
| `vistaplot.mesh_surfaces(srf_lst, nu=30, nv=30)` : passe par `gbs.make_surf3d_actor` puis `pv.PolyData` | `vistaplot.py:128` | — | — | indirect | idem | — |
| `vistaplot.add_surfaces_to_plotter(...)`, `plot_surfaces(...)` | `vistaplot.py:141`, `155` | — | — | `test_json.py`, `test_BSSurface.py` | idem | — |
| `vistaplot.add_bscurve_control_polygon`, `add_points`, `lines_from_points`, `vtk_col_name_to_hex` | `vistaplot.py:6-49` | — | — | — | idem | — |
| `vistaplot.mesh_to_polydata(mesh)`, `plot_mesh(mesh, ...)` : maillage BREP | `vistaplot.py:165`, `179` | — | — | `test_brep_mesh.py` | idem | BREP ; News.md l. 25 |
| `plotlyplot.plot_bs_curve_2d(curves, width, height, ctrl_pts_on, crv_pts_on, showlegend, proj_func)` : figure Plotly de courbes 2D (une, liste ou dictionnaire nommé) | `python/plotlyplot.py:137` | — | — | — | module `pygbs.plotlyplot` | notebooks continuity, foils_param |
| `plotlyplot.plot_curve_curvature(crv, width, height)` : log10 de la norme de la dérivée seconde | `plotlyplot.py:47` | — | — | — | idem | notebook foils_param |
| `plotlyplot.add_bs_curve_to_fig`, `pts2d_to_xy`, `xy_from_pt2d`, `xy_from_crv_eval` | `plotlyplot.py:7-82` | — | — | — | idem | — |
| `vtkplot.make_sgrid_actor(sgrid, color, edges_on, grid_only)`, `vtkplot.render_actors(actor_lst, bg_color)` (bloquant) | `python/vtkplot.py:11`, `22` | — | — | `test_mesh.py` (rendu neutralisé) | module `pygbs.vtkplot` | — |
| `bsCurveEditor.BsCurveEditor(crv, ranges)` : curseurs `ipywidgets` sur les pôles, patron observateur (`register_observer`, `build_curve`, `build_poles_sliders`) | `python/bsCurveEditor.py:6-88` | — | — | — | `pygbs.BsCurveEditor` (importé par `__init__.py`) | non testé |
| `vtk_bind.h` : convertisseurs pybind11 entre `vtkSmartPointer<T>` et les objets VTK Python (`vtkPythonUtil`) | `python/vtk_bind.h:1-153` | origine Kitware / SMTK (`vtk_bind.h:5-6`) | — | — | — | — |

### Installation, import, dépendances

- Le module compilé est la cible `pygbs` de sortie `gbs` (`python/CMakeLists.txt:9-27`, `56`), installée dans `site-packages/pygbs/` avec **tous les `*.py` de `python/`** (`python/CMakeLists.txt:58-79`). Imports : `import pygbs.gbs as gbs`, `from pygbs import vistaplot, plotlyplot, vtkplot`, `from pygbs import BsCurveEditor`.
- `python/__init__.py` contient `from .bsCurveEditor import BsCurveEditor` : **`import pygbs` importe `numpy` et `ipywidgets`** (`bsCurveEditor.py:1-3`). `ipywidgets` n'est pas dans la liste de la CI (`ci.yml:155-175`) ; il y vient sans doute par `pythreejs` (déduit).
- Dépendances par module : `gbs` (binaire) lié à VTK et `gbs-render`, et il lui faut le VTK Python du même build (`vtk_bind.h:15`) ; `vistaplot` : `pyvista`, `numpy` ; `plotlyplot` : `plotly` (absent de la CI et du ReadMe) ; `vtkplot` : `vtkmodules` ; `bsCurveEditor` : `ipywidgets`, `numpy`.
- CMake : `GBS_USE_RENDER` vaut `OFF` par défaut (`CMakeLists.txt:144`) mais est forcé à `ON` dès que `GBS_BUILD_TESTS` ou `GBS_USE_PYTHON_BINDINGS` est actif, tous deux `ON` par défaut (`CMakeLists.txt:312-314`). `find_package(VTK COMPONENTS ...)` est appelé sans condition (`CMakeLists.txt:101-103`). Les exemples C++ demandent `GBS_BUILD_EXAMPLES=ON` (`CMakeLists.txt:147`, `gbs-render/CMakeLists.txt:21-23`).

### Ce qui marche hors écran, ce qui est testé

- **Bloquant, pas de mode hors écran** : `gbs::plot` (`renderWindowInteractor->Start()`, `vtkGbsRender.h:103`), donc `gbs.plot_curves`, `gbs.plot_curves_2d`, `gbs.plot_surfaces` ; `vtkplot.render_actors` (`vtkplot.py:42`). Sans utilisateur ils ne rendent pas la main, et l'interacteur tient le GIL (`conftest.py:8-11`).
- **Hors écran possible** : tout ce qui fabrique un acteur ou un `PolyData` sans fenêtre (`gbs.make_actor`, `make_structuredgrid`, `vistaplot.mesh_curves`, `mesh_surfaces`, `add_*_to_plotter`, `mesh_to_polydata`) avec un `pv.Plotter(off_screen=True)` créé par l'appelant, puis `screenshot`. `vistaplot.plot_curves`, `plot_surfaces`, `plot_mesh` créent eux-mêmes un `pv.Plotter()` sans option : ils ne sont hors écran que par `pyvista.OFF_SCREEN = True` ou la variable `PYVISTA_OFF_SCREEN`. `plotlyplot` ne dépend d'aucun écran (il rend une `Figure`).
- **Modèle de rendu hors écran du dépôt** : `docs/sources/examples/gallery.py` : `pv.Plotter(off_screen=True, window_size=(800, 600))`, `add_mesh`, `view_isometric()`, `screenshot(png)`, `close()` (`gallery.py:191-203`) ; sous Linux sans écran, `xvfb-run -a` (`gallery.py:8`, `ci.yml:349`). `gbs_examples.plot_case(result, case, off_screen=True)` suit le même schéma (`gbs_examples.py:1078-1100`). Ces deux fichiers ne tracent que du BREP.
- **`conftest.py`** : sans `GBS_TEST_PLOT_ON`, remplace `gbs.plot_curves`, `plot_curves_2d`, `plot_surfaces`, `vtkplot.render_actors` par une fonction vide, et `pyvista.Plotter.show` aussi en local ; en CI (`CI` ou `PYVISTA_OFF_SCREEN`), `pyvista.OFF_SCREEN = True`, sauf sous Windows où `Plotter.show` est neutralisé (pas de contexte GL, `conftest.py:36-42`).
- **Tests** : aucun test n'affirme quoi que ce soit sur une image ou un acteur. Les aides sont seulement exécutées : `vistaplot.add_*_to_plotter` dans `test_json.py` et `test_BSSurface.py`, `mesh_to_polydata` dans `test_brep_mesh.py`, `vtkplot.make_sgrid_actor` et `gbs.make_actor` dans `test_mesh.py`. `plotlyplot` et `BsCurveEditor` ne sont appelés par aucun test. `test_examples.py` (cas de `gbs_examples`) et `test_notebooks.py` (`booleans.ipynb`, `meshing.ipynb`, sautés sous Windows en CI) ne couvrent que le BREP ; les notebooks de `docs/sources/theory/` ne sont pas exécutés par les tests.
- C++ : pas de test de `gbs-render` ; les appels à `gbs::plot` des tests sont gardés par `PLOT_ON` (`TEST_PLOT_ON` en commentaire dans `tests/CMakeLists.txt:6`).

### Concepts et invariants

- Couleurs : triplets RGB dans [0, 1] ; défauts : courbe tomate (255, 99, 71)/255, surface (51, 161, 201)/255, points 0,3 gris (`vtkcurvesrender.h:379`, `vtkSurfaceRender.h:122`, `gbsbindrender.cpp:75`).
- Les points 2D (et 1D) sont complétés par des zéros pour VTK (`make_vtkPoint`, `vtkcurvesrender.h:62`).
- Une surface est tracée par une grille régulière n1 × n2 en paramètres, pas par déviation (`vtkSurfaceRender.h:124`, « TODO: improve discretization ») ; normales calculées par VTK (« TODO use surface's normals », `vtkSurfaceRender.h:34`).
- Les acteurs passent entre C++ et Python comme de vrais objets VTK Python (`vtk_bind.h`) : on peut appeler `actor.GetProperty().SetColor(...)` (`test_mesh.py:72`).

### Limites connues

- Défauts différents entre C++ et Python pour `make_actor(surface)` : 30 × 30 en C++, 200 × 200 en Python (`vtkSurfaceRender.h:122`, `gbsbindrender.cpp:61`).
- `gbs.plot_curves*` et `gbs.plot_surfaces` n'acceptent que des listes de `BSCurve` / `BSSurface` non rationnelles (`gbsbindrender.cpp:29-39`).
- `vistaplot.add_surfaces_to_plotter` modifie son argument par défaut `col_lst=[]` (`col_lst.append(def_col)`, `vistaplot.py:143-144`) : la liste par défaut grossit d'un appel à l'autre, et une liste passée par l'appelant est modifiée.
- `vistaplot.vtk_col_name_to_hex` ignore son argument (toujours `'Peacock'`) et appelle `colors.GetColor3ub` sur `pyvista.plotting.colors` (`vistaplot.py:16-26`) : probablement cassé (non exécuté ici).
- `vistaplot.mesh_curves` ignore `npt_min`, `deviation`, `npt_max` (`vistaplot.py:73`) ; `mesh_surfaces` ne convertit en 3D que les `BSSurface2d` (`vistaplot.py:131-132`).
- `plotlyplot.pts2d_to_xy` avec `proj_func` utilise `pt` avant de le définir (`plotlyplot.py:16`) : `NameError` (déduit de la lecture).
- `vtkSurfaceRender.h` inclut `topology/tessellations.h`, `halfEdgeMeshRender.h`, `halfEdgeMeshQuality.h` (`vtkSurfaceRender.h:3-5`) pour du code aujourd'hui en commentaire (`vtkSurfaceRender.h:146-166`) : coût de compilation sans usage.
- `plotlyplot` est 2D seulement ; `BsCurveEditor` ne marche que dans Jupyter.

### Performances

Aucun chiffre trouvé.

### Exemples et illustrations existants

- `gbs-render/examples/vtk_render.cpp` (569 l.) : scènes `BSC`, `BSC_option`, `dev`, `points`, `surfNRUBS_points`, `surf_points`, `editCurve`, choisies par argument ; `vtk_interaction.cpp` (641 l.) : `interctor`, `movepoint`, `Picking`, `moveGlyph`. Interactifs, non lancés en CI, construits sur option.
- Notebooks `docs/sources/theory/` : `continuity.ipynb` et `foils_param.ipynb` (`plotlyplot`), `gordon.ipynb` et `loft.ipynb` (`vistaplot`).
- Images `img/` utilisées par ReadMe.md (l. 6-26) : `foilApproximation.png`, `pointSurfInterp.png`, `curve_surface_intersection.png`, `loft.png`, `surf_approx.png`, `offset2d.png`, `foil_offset.png`, `curves_on_surface.png` (captures de fenêtres VTK). `GBSstructure.png`, `NURBS_circle_arc.gif`, `SurfaceExtension.png`, `blade1.png`, `curves_on_surf.png` sont dans `img/` sans être citées par les lignes relevées du ReadMe.

### Points d'attention pour la doc

- ReadMe.md l. 92-93 et 109 dit le rendu « optionnel » ; il est en fait construit dès que les tests ou les bindings le sont, et VTK est cherché dans tous les cas. Le ReadMe ne cite ni `plotly` ni `ipywidgets`.
- Pour une doc générée hors écran, le modèle à suivre est `gallery.py` (plotter hors écran créé par l'appelant + `vistaplot.add_curves_to_plotter` / `add_surfaces_to_plotter`), pas `plot_curves` / `plot_surfaces`.
- Trois familles de tracé se recouvrent (`gbs.plot_*` bloquant, `vtkplot`, `vistaplot`) ; la doc devrait en recommander une (`vistaplot` pour le 3D, `plotlyplot` pour le 2D) et marquer les autres comme héritées.
- Fautes de noms : `interctor`, `surfNRUBS_points` (exemples), `gbsbindrender.cpp` (variables `srf_lst` pour des courbes).
- `import pygbs` qui exige `ipywidgets` est une surprise à signaler dans la page d'installation.
- Figures utiles : une planche « courbe avec polygone de contrôle et peigne de courbure » (`crv_dsp`, `make_curvature`) ; les notebooks de théorie exécutés hors écran.

---

## Thème E4 : Pont OpenCASCADE (`gbs-occt/`)

Bibliothèque partagée optionnelle, namespace `occt_utils`, qui convertit des courbes et surfaces gbs vers des objets OCCT et enveloppe quelques algorithmes d'OCCT. Elle sert surtout de référence dans les tests ; rien dans le reste de gbs n'en dépend.

Activation : `-DGBS_USE_OCCT_UTILS=ON` (`CMakeLists.txt:150`, `331-338`), `OFF` par défaut ; `find_package(OpenCASCADE REQUIRED)`. OCCT 7.x et 8.x (`harray1.h`, ReadMe.md l. 98-99). **Aucun binding Python** : `python/CMakeLists.txt` ne lie pas `gbs-occt`, et aucun `python/*.cpp` ne l'inclut (la seule mention est un renvoi à une note dans un commentaire, `gbsBindBrepOps.cpp:4`).

### `gbs-occt/curvesbuild.h` (259 l.) + `.cpp` (327 l.), `surfacesbuild.h` (57 l.) + `.cpp` (65 l.) (`occt_utils`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `BSplineCurve(const BSCurve<double,2>&)`, `BSplineCurve(const BSCurve<double,3>&)` : gbs vers `Geom2d_BSplineCurve` / `Geom_BSplineCurve` | `curvesbuild.h:119`, `138` | — | tests_bscurve.ctor ; tests_basis_functions.eval_curve | — | — | — |
| `NURBSplineCurve(const BSCurveRational<double,2>&)`, `(...,3>&)` : idem, rationnel (poids extraits) | `curvesbuild.h:127`, `146` | — | tests_bscurve.ctor_rational | — | — | — |
| `BSplineCurve(pôles, [poids], nœuds, multiplicités, degré)` : 7 surcharges depuis des conteneurs standard ; celle à pôles 4D extrait les poids | `curvesbuild.h:49-118` | — | tests_bscurve.ctor, ctor_rational | — | — | — |
| `extract_weights(poles)` : (pôles cartésiens, poids) depuis des pôles homogènes | `curvesbuild.h:22` | — | indirect | — | — | — |
| `bscurve_c1(...)` (11 déclarations) : interpolation de points avec tangentes par `GeomAPI_Interpolate` | `curvesbuild.h:158-232` ; `curvesbuild.cpp:40-108` | OCCT `GeomAPI_Interpolate` | tests_curvebuild.bsc_c1 | — | — | — |
| `bscurve_c2_approx(pts, tgs, tol)` (2D, 3D, gabarit) : approximation variationnelle sous contraintes | `curvesbuild.h:236-258` ; `curvesbuild.cpp:143-327` | OCCT `AppDef_Variational` (déduit de `Variational.Approximate()`, `curvesbuild.cpp:222`) | tests_curvebuild.bscurve_c2_approx | — | — | — |
| `to_bs_list(lst)`, `bs_from_list(lst, tol)` : conversion en B-splines puis fusion en une courbe C2 | `curvesbuild.h:155-156` ; `curvesbuild.cpp:23`, `122-138` | OCCT `GeomConvert`, `Approx_Curve3d` | — | — | — | — |
| `BSplineSurface(const BSSurface<double,3>&)` et `BSplineSurface(pôles, ku, kv, mu, mv, degU, degV)` | `surfacesbuild.h:38`, `20` | — | tests_surfacebuild.from_std_container ; tests_bssurf.derivatives | — | — | — |
| `half_planeX(ax, x_positive)`, `half_planeY(ax, y_positive)` | `surfacesbuild.h:47-48` | — | — | — | — | — |
| `loft_occ(lst)` (3 surcharges) : surface par sections | `surfacesbuild.h:49-51` ; `surfacesbuild.cpp:36-56` | OCCT `GeomFill_NSections` | — | — | — | — |

### `gbs-occt/containers.h` (126 l.), `geomprim.h` (56 l.), `brepbuilders.h` (158 l.), `harray1.h` (47 l.), `export.h` (69 l.), `intersections.h` (18 l.) + `.cpp`, `measure.h` (13 l.) + `.cpp`, `funtionsforsolver.h` (28 l.) + `.cpp`, `discetize.h` (7 l.)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `coord`, `point`, `vector` : `std::array<double,2|3>` vers `gp_XY(Z)`, `gp_Pnt(2d)`, `gp_Vec(2d)` | `geomprim.h:12-35` | — | tests_geomprim.point, template_dim | — | — | — |
| `col_from_vec<T>` (3 surcharges), `col2_from_vec<T>(v, nj)`, `col_from_list<T>` (3), `to_math_vec`, `from_math_vec`, `to_sh_list` | `containers.h:21-124` | — | tests_surfacebuild.from_std_container | — | — | — |
| `HArray1<T>` : nom commun aux tableaux « handle » d'OCCT 7 et 8 | `harray1.h:25-46` | — | indirect | — | — | News.md l. 33 |
| `to_edge` (2), `to_wire` (2), `to_face`, `to_shell(first, last, tol)`, `explode` (4), `get_type<T>` | `brepbuilders.h:18-152` | OCCT `BRepBuilderAPI`, couture | (tests BREP OCCT) | — | — | topologie OCCT |
| `add(geom, writer, scale=1000)` (3), `to_iges(first, last, f_name, scale=1000)` (3 surcharges) : IGES par OCCT | `export.h:14-68` | OCCT `IGESControl_Writer` | — | — | — | — |
| `etrema_CS`, `nearest_CS` (courbe / surface), `etrema_PC`, `nearest_PC` (point / courbe), `tol=1e-6` | `intersections.h:13-16` ; `intersections.cpp` | OCCT `Extrema_ExtCS`, `Extrema_ExtPC` | tests_intersections.nearest_CS, nearest_PC | — | — | — |
| `area(shape)`, `length(shape)`, `length(Adaptor3d_Curve)`, `length(Adaptor2d_Curve2d)`, `cg_lineical(shape)` | `measure.h:8-12` ; `measure.cpp` | OCCT `BRepGProp` | — | — | — | — |
| `MultipleVarFunctionWithHessian(epsilon)` : gradient et hessien par différences finies pour les solveurs `math_*` d'OCCT | `funtionsforsolver.h:9-27` | différences finies (déduit) | tests_funtionsforsolver.multi_var_min | — | — | — |
| `discetize.h` : namespace vide | `discetize.h:1-7` | — | — | — | — | fichier vide |

### Tests et CI

- `gbs-occt/tests/CMakeLists.txt` : un seul exécutable `gbs-occt_tests` avec tous les `tests_*.cpp`, lié à `gbs-occt`, OCCT, libIGES, TBB, enregistré par `add_test`. Hors BREP : `tests_curvesbuild.cpp` (7 cas, dont `tests_bscurve.perf_occt` et `tests_basis_functions.eval_curve_perf`), `tests_surfbuild.cpp` (3 : from_std_container, derivatives, offset_surface_derivatives), `tests_geomprim.cpp` (2), `tests_functionsforsolver.cpp` (1), `tests_intersections.cpp` (2), `tests_iges_writer_occt.cpp` (3 : rational_circle_3d, rational_circle_2d, rational_surface). BREP et STEP : `tests_brep2_occt`, `tests_brep3_occt`, `tests_brep_iges_occt`, `tests_step_occt`.
- CI : `GBS_USE_OCCT_UTILS=OFF` dans la matrice principale (`ci.yml:264`, `281`). Tâche `occt` séparée, Ubuntu seul, sur OCCT 8 et OCCT 7, Clang, sans bindings Python : construit la cible `gbs-occt_tests` et lance `ctest --test-dir build/gbs-occt` (`ci.yml:374-470`).

### Concepts et invariants

- Conversion **gbs vers OCCT seulement** : aucune fonction ne rend un objet gbs depuis un `Geom_BSplineCurve` ou une `Geom_BSplineSurface`.
- `double` seulement, dimensions 2 et 3 pour les courbes, 3 pour les surfaces.
- Nœuds : gbs plats, OCCT distincts + multiplicités (`unflat_knots`, `curvesbuild.h:123`).
- Pôles rationnels : gbs homogènes, OCCT cartésiens + poids (`extract_weights`, `curvesbuild.h:22-41`).
- Pôles de surface : gbs u le plus rapide ; `col2_from_vec` remplit `arr(i, j) = v[i + ni*j]` (`containers.h:91-99`).
- `occt_utils` fait `using namespace gbs;` (`curvesbuild.h:20`, `surfacesbuild.h:16`).
- Indices OCCT à partir de 1 (`iStart = 1`, `containers.h:49`).

### Limites connues

- Pas de conversion d'une `BSSurfaceRational` (aucun `NURBSplineSurface`) ; pas de courbe 1D ; pas de conversion des primitives ni des courbes non B-spline.
- `export.h::to_iges` applique une échelle de 1000 par défaut (mètres vers millimètres, unité « MM », `export.h:14`, `37`).
- `measure.cpp:30` lève `Standard_Failure("Not implemented.")` pour certains types de formes dans `length(shape)`.
- `curvesbuild.cpp:235` : « TODO: remove duplicat code » (versions 2D et 3D de `bscurve_c2_approx` recopiées).
- `bscurve_c1(NCollection_Array1<gp_Pnt>, NCollection_Array1<gp_Vec>, ...)` et la surcharge `(pt_lst, pr_lst, t1, t2, ...)` sont déclarées deux fois (`curvesbuild.h:186-190` et `233-237` ; `212-217` et `218-224`).
- Tests de performance (`perf_occt`, `eval_curve_perf`) dans la suite fonctionnelle ; ReadMe.md l. 104 prévient qu'il faut les lancer en Release.
- Environnement local : OCCT 8.0.1 seulement ; OCCT 7 n'est vérifié qu'en CI.

### Performances

- `bench/results_compare_occt.txt` (gbs contre OCCT 8.0.0, 64 fils, -O3) : `value(u)` d'une courbe par appel, gbs 4,3x plus rapide à 1 000 points (0,0731 ms contre 0,3147 ms), 4,27x à 1 000 000 (31,5 ms contre 134,3 ms). Ce banc (`bench/bench_compare_occt.cpp`, option `GBS_BUILD_COMPARE_BENCH`, `bench/CMakeLists.txt:53-64`) compare gbs à OCCT ; il ne mesure pas le pont lui-même.
- News.md l. 200-204 : évaluation par appel environ 4x plus rapide qu'OCCT, évaluateurs en lot 12 à 30x, approximation 2,5 à 9x (détails dans les thèmes du noyau).
- Coût de conversion gbs vers OCCT : aucun chiffre trouvé.

### Exemples et illustrations existants

- `gbs-occt/tests/tests_curvesbuild.cpp` : tests_bscurve.ctor et ctor_rational (conversion puis comparaison point à point).
- `gbs-occt/tests/tests_surfbuild.cpp` : tests_bssurf.derivatives (dérivées gbs contre OCCT).
- `gbs-occt/tests/tests_iges_writer_occt.cpp` : écrire avec `IgesWriter`, relire avec `IGESControl_Reader`.
- Aucune image.

### Points d'attention pour la doc

- ReadMe.md l. 3 : « curves and surfaces can be converted to OpenCASCADE's objects » : vrai en C++ seulement, dans un sens seulement, sans les surfaces rationnelles, et sur option de compilation. À préciser.
- Fautes dans les noms publics : `etrema_CS`, `etrema_PC` (extrema), `funtionsforsolver.h` (functions), `discetize.h` (discretize), `cg_lineical`, `poles_and_weigts`. Asymétrie `BSplineCurve` / `NURBSplineCurve` pour les courbes mais `BSplineSurface` seul.
- `gbs-occt/export.h` (IGES par OCCT) n'a rien à voir avec `GBS_EXPORT` ; il fait doublon avec `gbs-io/iges.h` (IGES par libIGES).
- Le namespace est `occt_utils`, pas `gbs::occt` ; la cible CMake exportée s'appelle `occt`.
- `brepbuilders.h` et `measure.h` traitent de la topologie OCCT (`TopoDS_*`), sans lien avec `gbs::brep`.
- Sans test : `loft_occ`, `half_plane*`, `to_iges`, `bs_from_list`, `area`, `length`, `cg_lineical`.

---

## Thème E5 : CUDA (`gbs-cuda/`)

État réel : **une ébauche expérimentale de 2022-2023, à l'abandon**. Elle ne contient qu'une fonction de base B-spline récursive pour GPU et son test ; elle n'est ni installée, ni construite en CI, ni reliée au reste de la bibliothèque.

### `gbs-cuda/basisfunctions.cuh` (102 l., `gbs`)

| Fonction ou classe | Source | Algorithme de référence | Tests C++ | Tests Python | Binding Python | Note |
|---|---|---|---|---|---|---|
| `basis_function(p, u, first, last)` : fonction de base de degré p, récursive, `__host__ __device__`, en `float` | `basisfunctions.cuh:26` | récurrence de Cox-de Boor (déduit, non cité) | `gbs-cuda/tests/tests_cudabasisfunction.cu` : gbs_cuda.basis_function (compare au CPU à 1e-6) | — | — | — |
| `basis_function(p, u, d, it, last)` : dérivée d'ordre d, récursive | `basisfunctions.cuh:73` | — | — | — | — | non testée |
| `device_vector<T>` (alias thrust), `Real = float`, `Id = unsigned int`, macro `KNOT_EPS 1e-6` | `basisfunctions.cuh:4-11` | — | — | — | — | — |

Fichiers liés hors du dossier : `gbs-mesh/types.h`, `gbs-mesh/halfedgemesh.h`, `gbs-mesh/tests/tests_halthedgemesh.cu` (voir E1 : structures sans fonctions, tests vides).

### Concepts et invariants

- Option `GBS_USE_CUDA`, `OFF` par défaut (`CMakeLists.txt:145`) : `find_package(CUDA REQUIRED)`, `enable_language(CUDA)`, standard CUDA 20, architecture 61 (`CMakeLists.txt:298-309`, « Max 61 for SB2 »).
- Simple précision seulement ; ordre des arguments `(p, u, first, last)`, différent de celui du CPU `(u, it, p, last)` (`tests_cudabasisfunction.cu:56-61`).

### Limites connues

- Dates (`git log --date=short -- gbs-cuda gbs-mesh/tests`) : 17fe0e6 2026-06-15 « test(mesh): run CPU half-edge test in CI; drop dead surfmesh stub » ; b17cf52 2026-06-14 « supprimer completement GoogleTest au profit de doctest » ; 04d8ed1 2023-12-12. Sur `gbs-cuda` seul, les derniers commits de fond sont de 2023 et 2022 : 703887d 2023-12-06 « add math module », c0f4d23 2023-03-20 « improve cuda support », f5790d6 2022-05-12. Les deux commits de 2026 sont des migrations mécaniques (cadre de test), pas du travail sur le code GPU.
- CI : `-DGBS_USE_CUDA=OFF` partout (`ci.yml:265`, `282`, tâche `occt`) ; les runners n'ont pas de GPU (`gbs-mesh/tests/CMakeLists.txt:1-3`).
- `gbs-cuda/tests/CMakeLists.txt` construit les exécutables mais n'appelle pas `add_test` : même avec CUDA, `ctest` ne les lance pas.
- `tests_cudabasisfunction.cu:5` contient `import math;` (module C++20) dans un fichier `.cu` : ne peut compiler qu'avec `GBS_USE_MODULES`, lui-même désactivé par défaut et en CI (déduit, non compilé ici).
- `CMakeLists.txt:303-304` écrit `%{CUDA_ARCHITECTURES}` au lieu de `${...}` : la condition n'est jamais la variable voulue (déduit de la lecture).
- `gbs-cuda/CMakeLists.txt:1` : `# add_executable(trinter src/trinter.cu)`, fichier absent.
- Aucune évaluation de courbe ou de surface sur GPU, aucun lien avec les classes `BSCurve` / `BSSurface`.
- Rien n'est installé (pas de `INSTALL_HEADERS`, extension `.cuh` hors motifs).

### Performances

Aucun chiffre trouvé.

### Exemples et illustrations existants

Aucun, hors le test `gbs_cuda.basis_function`.

### Points d'attention pour la doc

- Ne pas présenter CUDA comme une fonctionnalité. Au plus une ligne : « ébauche expérimentale non maintenue, hors CI, non installée ».
- L'option `GBS_USE_CUDA` figure dans la liste des options CMake ; si la doc liste les options, la marquer « expérimental, non testé ».
- News.md ne mentionne pas CUDA (aucune ligne relevée) ; ReadMe.md non plus.
- Candidat au retrait avec `gbs-mesh/halfedgemesh.h`, `gbs-mesh/types.h` et `tests_halthedgemesh.cu`, qui posent en plus un conflit de noms avec `inc/topology` (E1).

## Thème F : Transverse (performances, notes de version, illustrations, module Python, infrastructure de doc)

Périmètre : `bench/`, `News.md`, `ReadMe.md`, `img/`, `python/` (structure du module, pas le détail des fonctions), `docs/`, `.github/workflows/ci.yml`. Rien n'a été compilé ni lancé hors introspection Python en lecture. Le BREP n'est cité que pour situer.

Environnement de vérification : `/Users/sebastien/micromamba/envs/dev-3.13` (macOS arm64, clang 21.1.8, libc++ 21, OCCT 8.0.1, TBB 2023.1.0, Eigen 5.0.1, cmake 4.4.3).

---

### 1. Bancs d'essai (`bench/`)

`bench/` est un projet CMake autonome (`bench/CMakeLists.txt`, 68 l., `project(gbs_bench)`, C++23, Release par défaut). Il n'est pas inclus par le `CMakeLists.txt` racine (seule mention : un commentaire l. 166 sur la couverture). Il pointe sur les en-têtes du dépôt (`GBS_ROOT`, `GBS_ROOT/inc`) et exige `Eigen3` et `TBB` (`find_package(... REQUIRED)`, l. 12-13). `bench/.gitignore` ignore `build/` et `build-compare/`.

Lancement générique : `scripts/build_bench.sh [cible...]` (configure `bench/build` en Ninja Release, construit, puis exécute chaque cible nommée). Aucun banc n'est lancé par la CI.

#### 1.1 Sources

| Fichier (date git) | Ce qu'il mesure | Référence de comparaison | Construction et lancement | Dépendances | Rejouable macOS arm64 / OCCT 8.0.1 |
|---|---|---|---|---|---|
| `bench_arc_length_derivatives.cpp` (2026-06-13) | ns par évaluation de `d_dm`, `d_dm2`, `d_dmu/v`, `d_dmu2/v2` et de leurs versions vectorisées `*s` ; surcoût de l'enveloppe vectorisée ; rapport ordre 2 / ordre 1. Courbe degré 3, 60 pôles ; surface (3,3), 30×30 pôles | gbs contre lui-même (boucle scalaire écrite à la main) | cible `bench_arc_length_derivatives`, sans argument | Eigen | Oui a priori (en-têtes seuls). Le drapeau `-march=haswell` du rapport est x86 : à retirer |
| `bench_eval_compare.cpp` (2026-06-13) | Évaluation d'une courbe (d=0), degrés 2 à 7 : ancien chemin récursif (copie locale dans le banc), évaluateur A2.3 actuel, `eval_value_deboor_cox` | gbs avant/après #30 | cible `bench_eval_compare`, sans argument | Eigen | Oui a priori |
| `bench_interp.cpp` (2026-06-13) | Temps total de `interpolate()` : courbe selon le nombre de points et le degré, surface selon le côté N de la grille | gbs contre lui-même (loi d'échelle) | cible `bench_interp`, sans argument | Eigen | Oui a priori |
| `bench_loft.cpp` (2026-06-15) | Résolution des pôles du loft à épine : boucle de `build_poles()` par colonne (ancien) contre `build_poles()` groupé (une factorisation) | gbs contre lui-même, pôles vérifiés identiques | cible `bench_loft`, sans argument | Eigen | Oui a priori |
| `bench_approx.cpp` (2026-06-16) | Temps total de `approx()` : courbe (libre et `approx_bound_fixed`) selon points et degré, surface selon N | gbs contre lui-même | cible `bench_approx`, sans argument | Eigen | Oui a priori |
| `bench_parallel.cpp` (2026-06-19) | `std::execution::seq` contre `par` sur les noyaux d'évaluation en masse, seuil de bascule, montée en nombre de fils (1 à 64), constructions par lot, identité bit à bit ; sections [1] à [9b] | gbs série contre gbs parallèle | cible `bench_parallel` (lie `TBB::tbb`), `scripts/build_bench.sh bench_parallel` | Eigen, TBB, `<execution>` avec politiques parallèles | **Non tel quel.** Le banc appelle `std::execution::par` directement (l. 197 et suiv.). La libc++ de l'env ne définit pas `__cpp_lib_execution` (`include/c++/v1/version` l. 428 : `# undef`). `gbs/execution.h:1-31` dit la même chose : sur libc++ d'Apple `GBS_PAR_EXEC` est vide, tout est série |
| `bench_extrema.cpp` (2026-10-19) | Temps par appel, nombre d'évaluations de la géométrie et distance atteinte pour les extrema (`gbs/extrema.h`) | Deux versions des en-têtes de gbs (NLopt/COBYLA avant, Newton après) : le même source compilé deux fois | cible `bench_extrema [out.csv]` ; comparaison requête par requête avec `bench/python/compare_extrema.py before.csv after.csv` | Eigen, TBB (et `-lnlopt` pour une version d'avant le retrait) | La version « après » : oui a priori. La comparaison demande un second arbre de sources d'avant le retrait de NLopt |
| `bench_compare_occt.cpp` (2026-11-19) | gbs contre OCCT : évaluation de courbe par appel et en masse, dérivées 1 et 2, surface, interpolation (chemin trié et chemin général `constrPoint`), approximation, insertion de nœud, élévation de degré | OpenCASCADE (`Geom_BSplineCurve`, `GeomAPI_Interpolate`, `GeomAPI_PointsToBSpline`) | option `-DGBS_BUILD_COMPARE_BENCH=ON` (OFF par défaut), cible `bench_compare_occt`, script `scripts/compare_bench.sh [ENV]` (env `gbs-occt8` par défaut, compilateur `clang++`, dossier `bench/build-compare`) | Eigen, TBB (`oneapi/tbb/global_control.h`, `info.h`), OpenCASCADE (FoundationClasses, ModelingData, ModelingAlgorithms), en-têtes `gbs-occt/` | Compilable a priori avec `scripts/compare_bench.sh dev-3.13` (OCCT 8.0.1 et `gbs-occt/harray1.h` présents), non vérifié. **Les lignes « bulk » ne sont pas comparables** : sur libc++ le chemin en masse de gbs est série, les rapports 12 à 30× mesurés sous Linux (64 fils) ne se retrouveront pas |
| `python/_harness.py` (2026-06-18) | Aide : échauffement, médiane et écart interquartile sur 11 répétitions, bannière d'environnement, chargement du module (`import gbs` de l'arbre de build d'abord, `pygbs.gbs` sinon) | | importé par les deux pilotes | numpy | Oui |
| `python/compare_curve.py` (2026-06-18) | Évaluation d'une courbe degré 3 (d = 0, 1, 2), en lot et point par point ; contrôle `max|pygbs - scipy|` sur 97 points | `scipy.interpolate.BSpline`, `geomdl` si présent | `PYTHONPATH=build/python:bench/python python bench/python/compare_curve.py` | numpy, scipy, geomdl (facultatif) | Oui (scipy 1.18.1 présent, geomdl absent : colonnes sautées). **Attention : réécrit `bench/python/results_curve.md`, fichier suivi par git** (chemin relatif à la racine) |
| `python/compare_build.py` (2026-06-18) | Construction : `interpolate_cn` degré 3 et `approx` à ~N/4 pôles | `scipy.interpolate.make_interp_spline`, `make_lsq_spline`, `geomdl.fitting.interpolate_curve` | idem, `compare_build.py` | idem | Oui, même réserve : réécrit `bench/python/results_build.md` |
| `python/compare_extrema.py` (2026-10-16) | Compare deux CSV de `bench_extrema` : requêtes où chaque version est plus proche (écart > 1e-9), gains et pertes max, requêtes en échec | | `python bench/python/compare_extrema.py before.csv after.csv` | bibliothèque standard | Oui |

Autres scripts liés (`scripts/`) : `coverage.sh`, `coverage_report.sh`, `cov_time.sh` (couverture, clang, `taskset` : Linux), `configure_profile.sh`, `build_profile.sh`, `analyze_ftime_trace.py`, `configure_pch.sh`, `build_pch_test.sh`, `configure_modules.sh`, `build_modules_test.sh` (audit de compilation), `occt_configure.sh`, `occt_build_test.sh`, `pytest_build_tree.sh`, `check_version.sh`, `build_test.sh`. Non lus en détail sauf `build_bench.sh`, `compare_bench.sh`, `pytest_build_tree.sh`.

#### 1.2 Rapports

Dates : `git log -1 --format=%ad --date=short`. Toutes les mesures ont été prises sous Linux x86-64, machine à 64 fils matériels, sauf mention. Aucun chiffre n'existe pour macOS arm64.

**`bench/REPORT.md`** (2026-06-13). Dérivées par abscisse curviligne. clang-21 `-O3 -march=haswell`, `double`, dim 3, meilleur de 7. Courbe degré 3, 60 pôles ; surface (3,3), 30×30.

| Mesure | Avant | Après | Rapport |
|---|---|---|---|
| Courbe `d_dm`, N = 1e6, réduction au span (PR #29) | 2196 ns | 182 ns | 12,0× |
| Courbe `d_dm2`, N = 1e6 (PR #29) | 5063 ns | 332 ns | 15,2× |
| `d_dm` degré 7 (PR #29) | 35161 ns | 4668 ns | 7,5× |
| Valeur (d=0), degré 3 : récursif contre A2.3 (#30) | 143 ns | 14,8 ns | 9,6× |
| Valeur (d=0), degré 7 (#30) | 4971 ns | 38,1 ns | 130,6× |
| `d_dm` degré 7 : après #29 contre A2.3 | 4668 ns | 90 ns | 52× |
| `d_dm2` degré 3, dérivées en une passe | 95 ns | 59 ns | rapport `d_dm2/d_dm` 1,88 → 1,21 |
| Surface `d_dmu2` (3,3), 30×30 | ~150 ns | ~110 ns | ~1,35× |

Enveloppes vectorisées `*s` : pas de surcoût mesurable (±5 à 11 %). Le rapport cite « 219 tests » : chiffre de l'époque.

**`bench/INTERP_AUDIT.md`** (2026-06-14). Interpolation. clang-21 `-O3 -march=haswell`.

| Mesure | Avant | Après | Rapport |
|---|---|---|---|
| Surface (3,3), grille 32×32, solution séparable | 606 ms | 0,413 ms | 1467× (~N⁶ → ~N²) |
| Surface 16×16 | 7,38 ms | 0,113 ms | 65× |
| Courbe n = 200, degré 9, assemblage en bande | 87,0 ms | 3,7 ms | 23× |
| Courbe degré 3, 800 points, LU creuse en ordre naturel | ~270 ms | 4,53 ms | ~60× |
| Courbe degré 3, 200 points | ~3,3 ms | 0,44 ms | ~7,5× |

Limite écrite : les constructeurs à contraintes dispersées (`constrPoint`, `bsc_constraint`) restaient denses à cette date (levé ensuite par #96, voir COMPARE_AUDIT).

**`bench/APPROX_AUDIT.md`** (2026-06-16). Approximation. clang-21 `-O3`, même machine.

| Mesure | Avant | Après | Rapport |
|---|---|---|---|
| `approx_bound_fixed`, 400 points, 50 pôles, degré 9 (assemblage en bande, PR 2) | 54,43 ms (18,74× le chemin en bande) | 2,39 ms (0,92×) | explosion en 2^p supprimée |
| Courbe degré 3, 800 points, 200 pôles (solution structurée, PR 3) | 72,1 ms | 1,04 ms | ~69× |
| Courbe degré 3, 100 points | 0,45 ms | 0,05 ms | ~9× |
| Surface (3,3), N = 32, 256 pôles (équations normales séparables) | 166,8 ms | 0,039 ms | ~4300× |
| Surface N = 8 | 0,08 ms | 0,004 ms | ~20× |

Contient aussi une liste de constats (A1 à A5, B1 à B3, C1 à C5, D, E) : défauts de `refine_approx` (C1, C2), gardes d'entrée incohérentes (C3), pas de moindres carrés pondérés (B3), nombres magiques (E3). `News.md` v0.5.0 dit C1/C3 corrigés (#65) ; l'état de C2, C4, C5, D, E n'est pas dit dans le rapport. À vérifier par le lot approximation.

**`bench/COVERAGE_AUDIT.md`** (2026-06-15). Couverture de tests (clang, `GBS_COVERAGE`, `scripts/coverage.sh`, un seul cœur par `taskset`).

| Fichier | Régions | Lignes | Branches |
|---|---|---|---|
| `basisfunctions.ixx` | 81,0 % | 88,2 % | 76,1 % |
| `bscurve.h` | 92,9 % | 95,5 % | 73,3 % |
| `bssurf.h` | 88,0 % | 91,2 % | 70,5 % |
| `bscinterp.h` | 97,7 % | 93,1 % | 95,5 % |
| `bssinterp.h` | 86,2 % | 86,0 % | 74,3 % |
| `knotsfunctions.ixx` | 90,6 % | 93,7 % | 83,1 % |
| `bssbuild.h` | 95,8 % | 97,2 % | 89,3 % |
| `bsctools.h` | 92,1 % | 97,3 % | 73,5 % |
| Total du périmètre | 88,6 % | 93,0 % | 78,3 % |
| Tout `gbs/` | 84,2 % | 81,5 % | 76,0 % |

Fichiers les moins couverts cités : `curveonsurface.h` 50 %, `curveline.h` 54 %, `curvecomposite.h` 58 %, `curvecircle.h` 69 %. Limite écrite : repli récursif en O(2^p) au-delà de `bspline_stack_max_degree = 24`, volontairement non testé. Chiffres de juin 2026, antérieurs à tout le BREP et aux ajouts v0.6 à v0.7.1.

**`bench/PARALLEL_AUDIT.md`** (2026-06-19). gcc-15 `-O3`, libstdc++ + TBB, 64 fils.

| Mesure | Série | Parallèle | Rapport |
|---|---|---|---|
| Courbe `value`, N = 1e6 | 44,45 ms | 4,62 ms | 9,6× |
| Courbe `d_dm`, N = 1e5 | 8,801 ms | 0,757 ms | 11,6× |
| Surface `value`, N = 1e5 | 7,650 ms | 0,755 ms | 10,1× |
| Point de surface décalée, N = 1e6 | 363,8 ms | 17,42 ms | 20,9× |
| Même noyau, 8 fils | 360,5 ms | 48,98 ms | 7,36× (efficacité 92 %) |
| Courbe `value`, N = 10, `par` sans seuil | | | 0,04× (25× plus lent) |
| Lot de K = 1000 interpolations (80 points) | | | 28,1× (34 à 35× après #91) |
| Lot de K = 1000 approximations | | | 21,4× |
| `crv.values()` livré, N = 10000 (seuil 1000) | 369,9 µs | 113,7 µs | 3,25× |
| SIMD (`-march=native -mfma`) sur l'évaluation | 44,4 ms | 44,1 ms | nul |

Constantes citées : `gbs::parallel_min_size = 1000`, `gbs::parallel_batch_min_size = 8` (`gbs/gbsconstants.h`). Résultats bit à bit identiques au série. Réserves écrites : `min_element` parallèle peut changer la graine en cas d'égalité ; `reduce` parallèle (aire de maillage) varie au dernier ulp ; le maillage Delaunay reste série. **Sur libc++ d'Apple tout est série** (§ 7 du TL;DR du rapport).

**`bench/COMPARE_AUDIT.md`** (2026-06-19) et **`bench/results_compare_occt.txt`** (2026-06-19, sortie brute). CPU 64 fils, Linux 6.8.0, clang 22.1.7 `-O3`, libstdc++ + TBB, OCCT 8.0.0, Python 3.11.13, numpy 2.4.3, scipy 1.16.1, geomdl 5.4.0. Rapport = référence / gbs.

| Mesure (C++) | gbs | OCCT | Rapport |
|---|---|---|---|
| Courbe `value`, par appel, N = 1e6 | 32,117 ms | 133,56 ms | 4,16× |
| Courbe `values` en masse, N = 1e5 | 0,4877 ms | 13,513 ms | 27,71× |
| Courbe `values` en masse, N = 1e6 | 11,460 ms | 135,67 ms | 11,84× |
| Dérivée première en masse, N = 1e5 | 0,7570 ms | 9,8871 ms | 13,06× |
| Surface en masse, N = 1e5 | 0,7599 ms | 23,212 ms | 30,55× |
| Surface d/du en masse, N = 1e6 | 12,607 ms | 294,68 ms | 23,38× |
| Interpolation degré 3, 201 points (LU en bande, #96) | 0,0249 ms | 0,0282 ms | 1,13× |
| Interpolation, 800 points | 0,1150 ms (1,1642 avant #96) | 0,1287 ms | 1,12× |
| Approximation degré 3, 100 points | 0,0231 ms | 0,2164 ms | 9,37× |
| Approximation, 800 points | 0,5453 ms | 1,3906 ms | 2,55× |
| Insertion d'un nœud (copie comprise), 20000 répétitions | 6,788 ms | 38,829 ms | 5,72× |
| **Élévation de degré +1 (copie comprise), 5000 répétitions** | 281,75 ms | 153,33 ms | **0,54× (OCCT 1,84× plus rapide)** |

| Mesure (Python) | pygbs | scipy | Rapport |
|---|---|---|---|
| `value(u)` point par point, N = 1000 | 0,540 ms | 2,455 ms | pygbs 4,5× |
| `value(U)` en lot, N = 1e6 (après #97) | 92,0 ms (950,6 avant) | 56,0 ms | **scipy 1,6× plus rapide** |
| `value(U)` en lot, N = 1000 | 0,140 ms | 0,060 ms | scipy 2,3× plus rapide |
| Interpolation degré 3, 50 points | 0,018 ms | 0,103 ms | pygbs 5,6× |
| Interpolation, 800 points | 0,226 ms | 0,235 ms | pygbs 1,04× |
| Approximation, 400 points | 0,266 ms | 0,274 ms | égalité |
| Interpolation, 800 points, geomdl | | 16003 ms | pur Python |

Réserves écrites : approximation non strictement comparable (gbs à nombre de pôles fixé, OCCT à tolérance) ; gain en masse dû en partie au parallélisme (64 fils) ; écart d'élévation de degré pollué par la copie, pas d'issue ouverte ; tinyspline et tinynurbs non comparés.

Écarts entre le rapport et les fichiers bruts :
- `results_compare_occt.txt` n'est pas la passe du tableau : par exemple évaluation par appel N = 1000 : 0,0731 / 0,3147 ms (4,30×) dans le brut, 0,0656 / 0,2737 (4,17×) dans le rapport. Les ordres de grandeur concordent.
- `bench/python/results_build.md` (2026-06-19) donne pour l'approximation à 800 points pygbs 1,2658 ms contre scipy 0,8258 ms (scipy devant), le rapport donne 0,701 contre 0,838 (pygbs 1,2×). Le rapport parle de variance d'une passe à l'autre. **Ne pas citer ce point comme une victoire.**
- `bench/python/results_curve.md` (2026-06-18) concorde avec le rapport (92,02 contre 56,04 ms à 1e6).

**`bench/python/README.md`** (2026-06-18). Environnement figé (`dev`, Python 3.11.13, numpy 2.4.3, scipy 1.16.1, geomdl 5.4.0), commande de lancement, règles d'équité. Pas de chiffres.

**`bench/NURBS_AUDIT.md`** (2026-09-29). Audit de fidélité au NURBS Book, pas de chiffres de temps. Tableau de verdicts par algorithme : A2.1 à A2.3, Eq 2.5, Eq 3.8, A3.1 à A3.3, A3.5, A3.6, A4.1 à A4.4, A5.1 à A5.6, Eq 5.36, A5.8, A5.9 à A5.11, A9.1, A9.4, Eq 9.63 à 9.67, § 10.3, § 10.5.1. Non implémentés et dits tels : A2.4, A2.5, A3.4, moindres carrés pondérés, surfaces balayées (§ 10.4), « swung » (§ 10.2), Coons (§ 10.5.2). Écarts volontaires : A5.3/A5.4/A5.6 réalisés par insertions répétées ; A5.11 avec une borne d'erreur recalculée au lieu des Eq 5.45/5.46. **Les numéros de ligne du tableau sont périmés** (`find_span` annoncé à `basisfunctions.ixx:278`, le commentaire A2.1 est aujourd'hui à la l. 270 ; `bezier_poles` par A5.6, ajouté en v0.6.0, n'y figure pas). Le rapport dit l'écart § 10.3 « → #71 (open) » alors que `News.md` v0.5.0 le dit corrigé.

**`bench/COMPILE_AUDIT.md`** (2026-09-29 en git ; « Date : 2026-06-17 » dans le texte). Temps de compilation, clang++ 20.1.8, Linux, 64 cœurs, 4 unités de tests.

| Variante | Build à froid (CPU) | Recompilation de `tests_bscapprox` (`-j1`) |
|---|---|---|
| En-têtes (référence) | 67,7 s | 20,1 s |
| Modules C++20 (`GBS_USE_MODULES=ON`) | 68,5 s (+1 %, +7 s d'horloge) | 19,4 s |
| PCH (`GBS_USE_PCH=ON`) | 57,4 s (-15 %) | 16,6 s (-17 %) |

Les en-têtes propres à gbs pèsent ~10 % de l'analyse ; Eigen 34 %, STL 27 %. Conclusion du rapport : modules non retenus, PCH en option. Le texte écrit une fois `GBS_USE_PCCH` (faute). Il cite « Boost / NLopt » : NLopt a été retiré depuis (v0.6.0).

---

### 2. `News.md` (276 l., dernière modification 2026-11-23)

Lu : toutes les entrées hors BREP en entier ; les entrées `gbs-brep/` et `gbs-io/step` seulement par leur en-tête et par recherche de mots clés (algorithmes, chiffres).

Structure : « Unreleased », puis v0.7.1 (9 nov 2026), v0.7.0 (30 oct 2026), v0.6.0 (21 oct 2026), v0.5.1 (30 sep 2026), v0.5.0 (29 sep 2026), puis des entrées datées sans numéro de version de 2020 à 2022. Étiquettes git correspondantes : `v0.5.0`, `v0.5.1`, `v0.6.0`, `v0.7.0`, `v0.7.1`. Aucune note entre le 11 oct 2022 et la v0.5.0. La section v0.6.0 contient deux blocs de nouveautés (« Features » l. 94 puis « New features » l. 158, après « Build / tooling »).

#### 2.1 Apports hors BREP, par version (du plus ancien au plus récent)

| Version | Apport | Algorithme cité | Chiffre cité | Ligne |
|---|---|---|---|---|
| 01 oct 2020 | Première publication | | | 276 |
| 08 oct 2020 | Visualisation 3D | | | 274 |
| 12 oct 2020 | Début des bindings Python | | | 271 |
| 31 oct 2020 | Surface loft | | | 268 |
| 30 nov 2020 | Raccord et jonction de courbes, rendu, image `img/blade1.png` | | | 263-266 |
| 11 avr 2021 | Courbes depuis JSON, maillage transfini, discrétisation par courbure, abscisse curviligne, reparamétrisation, raccords Cn, approximation de surface, décalage 2D | | | 254-261 |
| 22 mai 2021 | Extension de courbes et surfaces, surfaces de révolution, export IGES, image `img/SurfaceExtension.png` | | | 248-252 |
| 10 sep 2021 | Noms à l'export IGES, objet fonction, rendu Jupyter | | | 242-245 |
| 08 mar 2022 | Surface de Gordon, approximation/interpolation de surface sous contraintes, gcc, maillage TFI | | | 236-240 |
| 11 oct 2022 | Courbes isoparamétriques de surface | | | 234 |
| v0.5.0 | Loft : paramètres v par longueur de corde moyennée (résultats différents de 0.4.x) | NURBS Book § 10.3 | | 196 |
| v0.5.0 | `find_span` en convention semi-ouverte | NURBS Book A2.1 | | 197 |
| v0.5.0 | Évaluateur sans allocation en O(p²), dérivées multi-ordres en une passe | (aucun numéro dans News ; A2.2/A2.3/A4.2 dans `bench/REPORT.md`) | dérivées de courbe ~12× ; par appel ~4× OCCT | 200 |
| v0.5.0 | Évaluateurs en masse parallèles au-dessus d'un seuil ; `offset_points`, `discretize` de surface | | 12 à 30× la boucle scalaire d'OCCT | 201 |
| v0.5.0 | Python : évaluateurs en masse rendant des tableaux numpy | | ~10× à 1 M de points | 202 |
| v0.5.0 | Interpolation : solutions en bande, creuses, séparables, puis LU en bande sans pivot | | ~10× sur 800 points ; plus rapide qu'OCCT et scipy à toutes les tailles testées | 203 |
| v0.5.0 | Approximation : assemblage en bande, moindres carrés structurés | | 2,5 à 9× OCCT | 204 |
| v0.5.0 | Loft : système en v factorisé une fois | | | 205 |
| v0.5.0 | `build_batch` (`gbs/execution.h`) | | | 206 |
| v0.5.0 | `elliptic_structured_smoothing` parallèle | | 5× à 10 k, 16× à 1 M de sommets, 64 cœurs | 207 |
| v0.5.0 | Réduction de degré `reduceDegree`, `reduceDegreeU/V` | NURBS Book A5.11 | | 210 |
| v0.5.0 | Hodographe `derivative_curve(crv, k)` (non rationnel) | NURBS Book A3.3 | | 211 |
| v0.5.0 | Dérivées de surface rationnelle | NURBS Book A4.4 | | 212 |
| v0.5.0 | Loft rationnel à épine, `loft_approx` | | | 213 |
| v0.5.0 | Dérivées vectorisées `d_dms`, `d_dm2s`, `d_dmus`, ... ; bindings acceptant une liste | | | 214-215 |
| v0.5.0 | `pygbs.gbs.__version__`, paquet CMake versionné | | | 216 |
| v0.5.0 | Corrections : `remove_knot` pour `num > 1` ; `refine_approx` ; loft rationnel ; Delaunay ; OCCT 8 ; `BSSurface.reverseV` inversait U | NURBS Book A5.8 ; Bowyer-Watson | | 219-224 |
| v0.5.0 | Outillage : doctest, `gbs/gbsconstants.h`, `GBS_USE_PCH`, `GBS_COVERAGE`, CI multi-plates-formes, recette conda retirée (conda-forge), rapports `bench/` | | | 227-232 |
| v0.5.1 | MSVC : plus de `/fp:fast /arch:AVX2` forcés (`GBS_MSVC_FAST_MATH`) ; CI MSVC | | | 190-191 |
| v0.6.0 | `arc_length_distrib_params` (loi s(ξ)), `uniform_distrib_params` | | | 185 |
| v0.6.0 | `gbs/bselementary.h` : arcs de coniques et surfaces élémentaires en NURBS exactes, `build_revolution`, `build_extrusion`, `build_cylinder/cone/sphere/torus` | ISO 10303-42 (paramétrisations) | | 172 |
| v0.6.0 | `gbs/primitives.h` : `Plane`, `CylindricalSurface`, `ConicalSurface`, `SphericalSurface`, `ToroidalSurface`, `LineCurve`, `EllipseCurve` | | | 164 |
| v0.6.0 | C++23 requis ; classes de topologie historiques retirées | | | 155-156 |
| v0.6.0 | Corrections : `Line::bounds()`, `add_dimension` rationnel, IGES rationnel | | | 150-152 |
| v0.6.0 | `gbs/intersect/` : `Box`, courbe-courbe, courbe-surface, surface-surface (formes closes puis marche), points de branchement, tangences | de Casteljau (subdivision de Bézier), Gauss-Newton | | 102-109, 122-126 |
| v0.6.0 | `bezier_poles` : décomposition de Bézier en une fois | NURBS Book A5.6 | booléen d'un cylindre B-spline rationnel : 63 s → 6 s | 135 |
| v0.6.0 | Marche le long du bord d'une surface B-spline | | booléen : 6,1 s → 2,3 s | 133 |
| v0.6.0 | `gbs/intersect/projection.h` : points les plus proches par Newton (Hessien complet, Gauss-Newton sinon), versions globales par subdivision | Newton, Gauss-Newton | | 104 |
| v0.6.0 | `gbs/minimize.h` : `nelder_mead` | Nelder-Mead | | 100 |
| v0.6.0 | `gbs-mesh/cdt.h` : `ConstrainedDelaunay` | Bowyer-Watson, bascules de Sloan, prédicats exacts de Shewchuk | | 98 |
| v0.6.0 | Extrema : rendent la distance (et non son carré) ; **rupture** des tolérances de `build_intersections`, `gordon`, TFI | Newton à la place de COBYLA (NLopt) | | 131 |
| v0.6.0 | `max_curvature_pos` corrigé (rendait autre chose), `curvature(crv, u)`, `compute_rolling_ball` | Brent, TOMS 748 (Boost.Math) | centres à 1e-15 au lieu de 1e-6, 3 à 10× plus rapide ; 9,9 µs contre 9,4 µs sur le cas tbs | 91, 130 |
| v0.6.0 | **Rupture** : NLopt retiré (`gbs/solvers.h`, paramètres `solver`, `n_bracket` des extrema de courbes, énumération Python `nlopt_algorithm`) | | | 92 |
| v0.6.0 | Python : sous-module `gbs.intersect` | | | 113 |
| v0.6.0 | `docs/sources/examples` : exemples visuels du BREP, galerie en artefact de CI | | | 95 |
| v0.7.0 | `area_properties` (aire et centre d'une chaîne plane fermée) | théorème de Green, Gauss-Kronrod à 15 points | exact sur B-spline polynomiale jusqu'au degré 7 | 63 |
| v0.7.0 | `curvature_comb`, `signed_curvature`, `left_normal` | | | 64, 66 |
| v0.7.0 | `gbs/curvebreaks.h` : `smooth_spans` | | | 65 |
| v0.7.0 | `gbs/quadrature.h` : `integrate_kronrod` ; `length`, `abs_curv` l'utilisent | Gauss-Kronrod adaptatif (Boost) | sur une plage de 1e-8 : 31 évaluations au lieu de 2 031 585 (57 ms) | 70 |
| v0.7.0 | Revues des intersections courbe-courbe, courbe-surface, formes closes, marche | | cercles concentriques : moins de 0,02 s jusqu'à R = 1000 | 69, 71, 73, 75 |
| v0.7.1 | `blossom` (forme polaire), en C++ et Python | de Boor avec une valeur par niveau (Ramshaw) | sans allocation jusqu'au degré 15 | 38 |
| v0.7.1 | `gbs/bssjoin.h` : `join_surfaces`, `join_curves` | (retrait de nœud : A5.8 dans le code, pas dans News) | | 40 |
| v0.7.1 | `gbs-io/knot_cleanup.h` : `clean_knots`, actif par défaut à l'export STEP et IGES | | | 41 |
| v0.7.1 | `normal_direction`, `discretize_with_normals` ; `gbs/surfaceoffset.h` supprimé | | 5e-11 aux pôles d'une sphère | 42 |
| v0.7.1 | `gbs-io/json.h`, `gbs-io/files.h`, `gbs-io/obj.h` | | | 39, 43 |
| v0.7.1 | `loft_pieces`, `extrapolated_v`, `extrapolated_v_by_lengths`, `slowest_across_v` | NURBS Book 10.3 | | 45 |
| v0.7.1 | `loft(curves, spine, v, q)` à paramètres imposés ; nœuds en v moyennés (**résultats changés**) | NURBS Book 9.8 | | 46, 56 |
| v0.7.1 | Corrections : `change_bounds` exact aux bornes, `trim` au nœud (`snap_to_knot`), `make_range` (**résultats changés**, jusqu'à 241 ulp pour n = 1000), `build_simple_mult_flat_knots(u1,u2,n,p)` (**résultats changés**), `discretize` de surface relance la première exception | | | 50-57 |
| Unreleased | `gbs/movingframe.h` : `MovingFrame` (repère à rotation minimale, Frenet, binormale fixe) | double réflexion de Wang, Jüttler, Zheng et Liu | | 6 |
| Unreleased | `gbs/offsets.h` : `OffsetSurface` à dérivées exactes de tout ordre, `offset_surface`, `offset_margin`, `primitive_offset` | règle de Leibniz | ~1e-7 aux pôles d'une sphère NURBS | 21 |
| Unreleased | `gbs/nsided.h` : `fill_n_sided`, `Ribbon`, `NSidedOptions`, `GuideSphere` | énergie de flexion minimale, règle de Dunavant ; surface transfinie de Kato essayée et écartée | 860 Mo et 26 s → 340 Mo et 7 s ; octant de sphère à 4e-4 avec sphère guide, 4 à 8 % du rayon sans | 13, 14, 26 |
| Unreleased | `gbs/bsctools.h` : `unify_curves`, `extrapolated(crv, dt)` ; renommage des espaces `bss_detail`, `bsc_detail` | | | 8, 23 |
| Unreleased | `gbs/curveoffset.h` : dérivées de `CurveOffset3D` corrigées, exactes à tout ordre | | | 30 |
| Unreleased | Interpolation de degré p par n ≤ p points : exception au lieu d'un accès hors bornes (#228) ; `check_degree`, `check_parameters` | | | 28 |
| Unreleased | `python/vistaplot.py` : normales exactes, plus de backend `pythreejs` par défaut | | | 25 |
| Unreleased | `gbs-render` : `scale_parts`, `add_value` | | | 32 |
| Unreleased | Build : dépréciations visibles, Boost par `BoostConfig.cmake`, `cmake/GbsVtkFmt.cmake` | | | 33 |

#### 2.2 Algorithmes et références cités dans `News.md` (liste complète, toutes entrées)

| Référence | Lignes de `News.md` |
|---|---|
| NURBS Book A2.1 | 197 |
| NURBS Book A3.3 | 211 |
| NURBS Book A4.4 | 212 |
| NURBS Book A5.6 | 135 |
| NURBS Book A5.8 | 219 |
| NURBS Book A5.11 | 210 |
| NURBS Book § 9.8 (« 9.8 ») | 56 |
| NURBS Book § 10.3 | 45, 196 |
| de Boor (algorithme, avec Ramshaw) | 38 |
| de Casteljau | 125 |
| Wang, Jüttler, Zheng et Liu (double réflexion) | 6 |
| Fritsch et Carlson (Hermite cubique monotone ; entrée BREP) | 17 |
| Bowyer-Watson | 98, 222 |
| Sloan (bascules) | 98 |
| Shewchuk (prédicats exacts) | 98 |
| Nelder-Mead | 100 |
| Brent | 91, 130 |
| TOMS 748 | 91, 130 |
| Gauss-Kronrod | 63, 70 |
| Gauss-Legendre, Chebyshev (entrée BREP) | 29 |
| Dunavant, Kato | 14 |
| Green | 9, 29, 63 |
| Leibniz | 21 |
| COBYLA (NLopt, remplacé) | 130, 131 |
| Pappus, Steiner (références de volume, entrées BREP) | 9, 15 |
| ISO 10303-42 | 172 |

`News.md` ne cite ni A2.2, ni A2.3, ni A4.2, ni A5.1, ni A9.x : ces numéros n'existent que dans le code et dans `bench/`.

#### 2.3 Références dans les commentaires du code (`gbs`, `gbs-mesh`, `gbs-io`, `inc`)

Résultat complet de `grep -rnE "NURBS Book|Piegl|\bA[0-9]+\.[0-9]+\b|de Boor|Tiller|Farin|Hoschek|doi|arxiv"` : 45 lignes, 19 fichiers. Aucune occurrence de Farin, Hoschek, `doi` ou `arxiv`. Aucune dans `gbs-mesh` ni `inc`.

| Référence | Fichier:ligne |
|---|---|
| A2.1 FindSpan | `gbs/basisfunctions.ixx:270`, `:305` |
| A2.2 BasisFuns | `gbs/basisfunctions.ixx:134`, `:250` ; `gbs/knotsfunctions.ixx:920` |
| A2.3 DersBasisFuns | `gbs/basisfunctions.ixx:162-163`, `:250`, `:391`, `:487`, `:614` ; `gbs/knotsfunctions.ixx:920`, `:945` ; `gbs/bssinterp.h:61` ; `gbs/bssapprox.h:100` ; `gbs/bscapprox.h:84` ; `gbs/bssurf.h:829` |
| A3.3 CurveDerivCpts, Eq. 3.8 | `gbs/bscanalysis.h:79` |
| A4.2 RatCurveDerivs | `gbs/basisfunctions.ixx:444`, `:560` |
| A4.4 RatSurfaceDerivs | `gbs/basisfunctions.ixx:559`, `:574` ; `gbs/bssurf.h:829`, `:1146` |
| NURBS Book § 4.5 (dérivées d'un quotient) | `gbs/offsets.h:19-20` |
| A5.6 (décomposition de Bézier) | `gbs/bscurve.h:243-244` ; `gbs/intersect/surface_pieces.h:95` |
| A5.7 (« A5.7 by A5.6 on each row and column ») | `gbs/intersect/surface_pieces.h:95` |
| A5.8 RemoveCurveKnot (p. 185) | `gbs/knotsfunctions.ixx:464`, `:576`, `:1066` ; `gbs/bssjoin.h:103-104` ; `gbs-io/knot_cleanup.h:22` |
| A5.11 DegreeReduceCurve, § 5.6, Eq. 5.41/5.42 | `gbs/knotsfunctions.ixx:1026-1027`, `:1165` ; `gbs/bscurve.h:672` |
| NURBS Book § 7.5 (arcs de cercle) | `gbs/bselementary.h:11` |
| A9.6, Eq. 9.63-9.67 (moindres carrés globaux) | `gbs/bscapprox.h:17-18` |
| NURBS Book Eq. 9.8 (nœuds moyennés) | `gbs/knotsfunctions.ixx:45-46` ; `gbs/bssbuild.h:298` |
| NURBS Book § 10.3 (surfaces par sections) | `gbs/loft/loftCurves.h:163` ; `gbs/loft/loftBase.h:174`, `:225` |
| de Boor (algorithme, valeur par niveau, Ramshaw) | `gbs/bsctools.h:28` |
| de Boor (stabilité de l'élimination sans pivot), Schoenberg-Whitney | `gbs/bscinterp.h:246` ; `gbs/gbsconstants.h:68` ; `gbs/bssbuild.h:298` |

Références relevées par une seconde recherche (noms propres), hors `gbs-io/step` :

| Référence | Fichier:ligne |
|---|---|
| T. Maekawa, « An overview of offset curves and surfaces », CAD 31(3), 1999 | `gbs/offsets.h:20` |
| Wang, Jüttler, Zheng, Liu, « Computation of rotation minimizing frames », ACM TOG 27(1), 2008 | `gbs/movingframe.h:11-12` |
| Ramshaw | `gbs/bsctools.h:28` |
| Bessel (tangentes) | `gbs/bscinterp.h:136`, `:170`, `:659` |
| Hermite | `gbs/bscinterp.h:250`, `:265`, `:319` ; `gbs/bssbuild.h:122` ; `gbs/gbsconstants.h:70` |
| Brent | `gbs/minimize.h:10` ; `gbs/bscanalysis.h:906`, `:910`, `:950`, `:993`, `:997`, `:1035` |
| TOMS 748 | `gbs/bscanalysis.h:1037` |
| Gauss-Kronrod | `gbs/quadrature.h:4`, `:15` ; `gbs/bscanalysis.h:123-146`, `:1214`, `:1225`, `:1242`, `:1349` ; `gbs/gbsconstants.h:18` |
| Nelder-Mead | `gbs/minimize.h:5`, `:109`, `:117`, `:214` |
| Levenberg | `gbs/intersect/projection.h:11`, `:140` |
| Dunavant | `gbs/nsided.h:433` |
| Kato | `gbs/nsided.h:33` |
| Bowyer(-Watson) | `gbs-mesh/cdt.h:7` ; `inc/topology/tessellations.h:104` |
| Sloan | `gbs-mesh/cdt.h:12`, `:583` ; `inc/topology/edgeRecovery.h:19` ; `inc/topology/tessellations.h:317` |
| Shewchuk | `gbs-mesh/cdt.h:20` ; `inc/topology/robustPredicates.h:6`, `:40`, `:68`, `:368`, `:435` ; `gbs/gbsconstants.h:17` |
| ISO 10303(-42) | `gbs/bselementary.h:8` ; `gbs/primitives.h:9` |

Écarts à noter :
- A5.1 (insertion de nœud), A5.9 (élévation de degré), A9.1, A9.4, A3.1, A3.2, A3.5, A3.6, A4.1, A4.3 ne sont nommés que dans `bench/NURBS_AUDIT.md`, pas dans le code. Le brief autorise à les citer depuis ce fichier, avec ses numéros de ligne périmés.
- `gbs/knotsfunctions.ixx:464` écrit « NURB book ».
- « A9.6 » (`gbs/bscapprox.h:17`) : le code attribue ce numéro aux moindres carrés globaux. Numéro non vérifié contre le livre.

---

### 3. `ReadMe.md` et images

`ReadMe.md` : 112 l., modifié le 2026-11-23. Pas de titres Markdown, seulement des intitulés en gras.

Contenu, dans l'ordre :
1. Deux phrases : bibliothèque d'en-têtes B-spline ; compatible OpenCASCADE (l. 1-3). « GBS is header library » (article manquant).
2. Huit images légendées (l. 5-26), toutes avec le texte alternatif « Screencast ».
3. Exemple Python d'interpolation (l. 28-47).
4. Trois exemples Python BREP : lecture STEP, écriture STEP, booléens/sections/balayages (l. 48-80), avec deux paragraphes de portée.
5. Installation conda-forge (l. 82-85).
6. Build depuis les sources, dépendances, options CMake (l. 87-112).

Aucune mention de : NURBS rationnelles, approximation en code, loft en code, maillage, IGES, JSON, performances, `News.md`, documentation en ligne, licence (LGPLv3, fichier `LICENSE.LGPLv3`), version.

#### 3.1 Validité des extraits de code

| Extrait | Verdict | Preuve |
|---|---|---|
| `gbs.interpolate_cn_3d_d(constraints, degree, gbs.KnotsCalcMode.CHORD_LENGTH)` (l. 42) | **Invalide.** Le nom n'existe ni dans les sources ni dans le module installé (`hasattr(gbs, "interpolate_cn_3d_d")` → `False`). `interpolate_cn_3d` n'apparaît que dans `python/pybind_interp.cpp:24`, fichier absent de `python/CMakeLists.txt` | grep `python/`, introspection |
| Même appel avec `gbs.interpolate_cn(constraints, degree, mode)` | Valide : rend un `BSCurve3d` (essai dans l'env) ; `gbs.interpolate_cn(pts, degree, mode)` aussi | `python/gbsBindInterpCurve.h:15-26`, essai |
| L'extrait n'a pas d'`import` | À compléter : `import pygbs.gbs as gbs` | |
| `brep.read_step`, `brep.explore_solids`, `brep.signed_volume`, `brep.write_step` (l. 50-60) | Noms présents | `python/gbsBindBrep.cpp:282`, `:307`, `:508`, `:599` ; module installé |
| `brep.make_prism`, `brep.cut`, `brep.check(...).ok()`, `brep.section` (l. 69-74) | Noms présents ; signatures non vérifiées (BREP hors périmètre). `disc_face`, `surface_1`, `surface_2` non définis dans l'extrait | `python/gbsBindBrepOps.cpp:187`, `:254`, `:282` ; `gbsBindBrep.cpp:443` |
| `gbs.Plane([[o],[z],[x]], [u1,u2,v1,v2])` (l. 73) | Valide : `Plane(ax, box)` avec ces formes | docstring du module installé |
| `gbs.intersect.surfaces(surface_1, surface_2)` (l. 75) | Valide : `surfaces(s1, s2, box1=None, box2=None, ...)` | `python/gbsBindBrepOps.cpp:144` ; module installé |

#### 3.2 Instructions d'installation

- `conda install -c conda-forge gbs` (recette dans `conda-forge/gbs-feedstock`). L'env `dev-3.13` contient bien un paquet `gbs-0.7.0-py313hd313d20_0` (conda-meta).
- Build : « channels conda-forge + ssg-aero » ; C++23 (clang ≥ 19, MSVC 2022, AppleClang ≥ 17) ; cmake ≥ 3.28, ninja ; eigen ≥ 3.3.9, libboost-devel, rapidjson, tbb-devel, libiges ; rendu : vtk ≥ 9.0 ; Python : pybind11, numpy, pyvista ; gbs-occt : occt 7.x ou 8.x ; tests : doctest, pytest.
- Options citées : `GBS_USE_OCCT_UTILS`, `GBS_USE_RENDER`, `GBS_USE_PYTHON_BINDINGS`, `GBS_BUILD_TESTS`.

Écarts avec `CMakeLists.txt:143-153` :
- Le README dit d'ajouter `-DGBS_USE_PYTHON_BINDINGS=TRUE` et `-DGBS_BUILD_TESTS:BOOL=TRUE` : ces deux options sont déjà `ON` par défaut. `GBS_USE_RENDER` et `GBS_USE_OCCT_UTILS` sont `OFF`.
- Options non mentionnées : `GBS_BUILD_STUBS` (ON, demande `pybind11_stubgen`, absent de l'env), `GBS_BUILD_DOC`, `GBS_BUILD_EXAMPLES`, `GBS_USE_PCH`, `GBS_USE_MODULES`, `GBS_COVERAGE`, `GBS_USE_CUDA`, `GBS_MSVC_FAST_MATH`, `GBS_HEAVY_COMPILE_JOBS`.
- Aucune commande complète (`cmake -B build ...`, `cmake --build`, `cmake --install`) : le README renvoie à `ci.yml`.
- « it doesn't need compilation » : vrai pour `gbs/`, mais `python/CMakeLists.txt` lie `gbs-render`, VTK et `libIGES::iges` sans condition : les bindings exigent VTK et libiges, ce que le README ne dit pas (il classe VTK comme option du rendu).
- pythreejs, nbclient, ipykernel, pytest-timeout (installés par la CI) et ipywidgets (importé par `pygbs/__init__.py` via `bsCurveEditor`) ne sont pas cités.

#### 3.3 Images de `img/` (13 fichiers, 4,16 Mo)

| Fichier | Taille | Dimensions | Utilisée par |
|---|---|---|---|
| `foilApproximation.png` | 216 468 o | 3616 × 1126 | `ReadMe.md:6` |
| `pointSurfInterp.png` | 519 914 o | 2490 × 1687 | `ReadMe.md:9` |
| `curve_surface_intersection.png` | 338 443 o | 1506 × 1428 | `ReadMe.md:12` |
| `loft.png` | 195 434 o | 1014 × 913 | `ReadMe.md:15` |
| `surf_approx.png` | 418 760 o | 1525 × 1266 | `ReadMe.md:18` |
| `offset2d.png` | 272 730 o | 1360 × 628 | `ReadMe.md:22` |
| `foil_offset.png` | 111 425 o | 1629 × 838 | `ReadMe.md:23` |
| `curves_on_surface.png` | 518 867 o | 2134 × 1017 | `ReadMe.md:26` |
| `SurfaceExtension.png` | 318 038 o | 1417 × 1024 | `News.md:252` seulement |
| `blade1.png` | 283 625 o | 1486 × 1431 | `News.md:266` seulement |
| `GBSstructure.png` | 404 401 o | 2061 × 2544 | **orpheline** |
| `NURBS_circle_arc.gif` | 7 218 o | 757 × 679 | **orpheline** |
| `curves_on_surf.png` | 553 972 o | 1861 × 1144 | **orpheline** (doublon probable de `curves_on_surface.png`) |

Recherche faite par `git grep` sur tout le dépôt, notebooks compris. Les images n'ont pas été ouvertes : leur contenu et leur actualité ne sont pas vérifiés. Aucune n'est produite par un script du dépôt (captures VTK d'origine inconnue, 2020-2022 d'après `News.md`). Aucune image BREP dans `img/` : la galerie BREP est un artefact de CI, non versionné.

---

### 4. Module Python

#### 4.1 Structure dans les sources

- `python/CMakeLists.txt` (76 l.) : `project(pygbs)`, une cible pybind11 `pygbs` dont la sortie s'appelle `gbs` (`OUTPUT_NAME "gbs"`). Sources : `gbsBindCurves.cpp`, `gbsBindSurfaces.cpp`, `gbsbindrender.cpp`, `gbsbindmesh.cpp`, `gbsbindinterp.cpp`, `gbsbindapprox.cpp`, `gbsbindbuildcurve.cpp`, `gbsBindBuildSurfaces.cpp`, `gbsBindCurveTools.cpp`, `gbsBindSurfaceTools.cpp`, `gbsBindShaping.cpp`, `gbsBindDiscretize.cpp`, `gbsBindBrep.cpp`, `gbsBindBrepOps.cpp`, `gbsbind.cpp`. Lie `gbs`, Eigen, VTK, `gbs-render`, TBB, `libIGES::iges`. Définit `GBS_VERSION_STR` depuis `project(gbs VERSION 0.7.1)`.
- Installation : la `.so` et tous les `python/*.py` dans `site-packages/pygbs/`. D'où le paquet `pygbs` : `__init__.py` (une ligne : `from .bsCurveEditor import BsCurveEditor`), `gbs.<abi>.so`, `vistaplot.py`, `plotlyplot.py`, `vtkplot.py`, `bsCurveEditor.py`.
- `python/gbsbind.cpp` (790 l.) : `PYBIND11_MODULE(gbs, m)` (l. 84), `m.attr("__version__")` (l. 86), puis appels dans l'ordre `gbs_bind_curves`, `gbs_bind_surfaces`, `gbs_bind_curveTools`, `gbs_bind_build_curve`, `gbs_bind_surfaceTools`, `gbs_bind_interp`, `gbs_bind_build_surface`, `gbs_bind_approx`, `gbs_bind_extrema<double,1|2|3>`, `gbs_bind_discretize`, `gbs_bind_shaping`, `gbs_bind_render`, `gbs_bind_mesh`, `gbs_bind_brep`, `gbs_bind_brep_ops` (l. 138-673). Tout est en `double`. Pas de docstring de module.
- Deux sous-modules seulement : `gbs.brep` (`python/gbsBindBrep.cpp:102`) et `gbs.intersect` (`python/gbsBindBrepOps.cpp:83`). Tout le reste (courbes, surfaces, interpolation, approximation, maillage, rendu VTK, IGES) est à plat dans `gbs`.
- Noms composés à la compilation : suffixes `1d`, `2d`, `3d` (`add_ext<dim>` dans `gbsBindCurves.h`, `gbsBindSurfaces.h`, `gbsbindbuildcurve.h`), `constrPoint{dim}d`, `bscurve{dim}d_approx_from_points`, `CurveCurveHit{2d,3d}`.
- Code mort : `python/pybind_interp.cpp` (définit `interpolate_cn_1d/2d/3d`, `interpolate_function`) n'est pas dans la cible. `gbsbind.cpp` garde en commentaire `__add__`, `__mult__`, `shr_BSCurve2d`, `len_curv`, `len_curv_fast`, `to_bscurverational_3d` (l. 98, 131, 302, 425-440, 629) et un second module `pygbs_render` (l. 785). `gbsbind.cpp:26` : `#include "gbsbindextrema.h" // TODO remove`.
- Fichiers `.pyi` : option `GBS_BUILD_STUBS` (`CMakeLists.txt:346-383`, `pybind11_stubgen`). Aucun stub dans le module installé ; la CI les désactive.

#### 4.2 Module installé dans `dev-3.13`

- `import pygbs; from pygbs import gbs` et `import pygbs.gbs as gbs` fonctionnent tous deux.
- Fichier : `.../envs/dev-3.13/lib/python3.13/site-packages/pygbs/gbs.cpython-313-darwin.so`, 7 453 504 octets, daté du **2026-11-19 12:02**.
- `gbs.__version__` = `0.7.1`. Le paquet conda enregistré est `gbs-0.7.0` : la `.so` vient donc d'un `cmake --install` local par-dessus le paquet. Pas de métadonnées pip (`importlib.metadata` : `pygbs` et `gbs` absents).
- `import gbs` seul réussit si le répertoire courant est la racine du dépôt, mais charge alors le dossier `gbs/` comme paquet d'espace de noms vide (`__file__` = `None`). Piège pour `bench/python/_harness.py`, qui tente `import gbs` en premier.

Noms publics de `gbs` hors `brep` (213, plus 2 sous-modules) :

Classes (83) : `BSCfunction`, `BSSfunction`, `BSCurve{1,2,3}d`, `BSCurveBase{1,2,3}d`, `BSCurveBaseRational{1,2,3}d`, `BSCurveRational{1,2,3}d`, `BSSurface{1,2,3}d`, `BSSurfaceBase{1,2,3}d`, `BSSurfaceBaseRational{1,2,3}d`, `BSSurfaceRational{1,2,3}d`, `Circle2d`, `Circle3d`, `ConicalSurface`, `Curve{1,2,3}d`, `CurveExtended{1,2,3}d`, `CurveJoin2d`, `CurveJoin3d`, `CurveOffset2d_bs`, `CurveOffset2d_func`, `CurveOffset3d_bs`, `CurveOffset_bs_base{1,2,3}d`, `CurveOffset_func_base{1,2,3}d`, `CurveOnSurface{1,2,3}d`, `CurveReparametrized{1,2,3}d`, `CurveReversed{1,2,3}d`, `CurveTrimmed{1,2,3}d`, `CylindricalSurface`, `ElementaryCurve`, `ElementarySurface`, `EllipseCurve`, `Geom{1,2,3}d`, `IgesExportReport`, `IgesWriter`, `Line{1,2,3}d`, `LineCurve`, `OffsetSurface`, `Plane`, `SphericalSurface`, `Surface{1,2,3}d`, `SurfaceJoin3d`, `SurfaceOfRevolution`, `ToroidalSurface`, `constrPoint{1,2,3}d`.

Fonctions (126) : `abs_curv`, `abs_curv_adaptive`, `add`, `add_dimension`, `adim`, `angle`, `approx`, `approx_bound_fixed`, `arc_length_distrib_params`, `basis_function`, `blossom`, `bscurve{1,2,3}d_approx_from_points`, `build_3pt_tg_vec`, `build_circle{1,2,3}d`, `build_circle_arc`, `build_cone`, `build_cylinder`, `build_derivate`, `build_ellipse{1,2,3}d`, `build_ellipse_arc`, `build_extrusion`, `build_integrate`, `build_poles`, `build_revolution`, `build_segment{1,2,3}d`, `build_simple_mult_flat_knots`, `build_sphere`, `build_torus`, `c3_connect`, `compute_rolling_ball`, `convert_constraints_to_delta`, `cross`, `curve_parametrization`, `derivative_curve`, `deviation_based_params`, `discretize_curve`, `discretize_curve_unif`, `discretize_surface_unif`, `discretize_surface_with_normals`, `dist`, `dot`, `ellipse_arc_angle`, `ellipse_arc_parameter`, `elliptic_structured_smoothing`, `eval`, `extended`, `extended_to_curve`, `extended_to_point`, `extention_to_curve`, `extention_to_point`, `extrapolated_v`, `extrapolated_v_by_lengths`, `extrema_curve_curve`, `extrema_curve_point`, `extrema_surf_curve`, `extrema_surf_pnt`, `find_span_range`, `flat_knots`, `gordonbs`, `interpolate`, `interpolate_c1`, `interpolate_c2`, `interpolate_cn`, `join`, `join_curves`, `join_surfaces`, `knots_and_mults`, `lattice_intersections`, `length`, `length_adaptive_15`, `length_adaptive_31`, `length_fast`, `loft`, `loft_pieces`, `loftbs`, `make_actor`, `make_curve3d_actor`, `make_points`, `make_shared`, `make_structuredgrid`, `make_surf3d_actor`, `max_coordinate`, `min_coordinate`, `move_to_constraints`, `move_to_constraints_delta`, `move_to_point`, `moved_to_constraints`, `moved_to_constraints_delta`, `moved_to_point`, `msh_curves_lattice`, `msh_curves_set`, `mult`, `neg`, `norm`, `normal_direction`, `offset_margin`, `offset_surface`, `plot_curves`, `plot_curves_2d`, `plot_surfaces`, `project_points`, `rotate`, `rotated`, `scale`, `scaled`, `slowest_across_v`, `solve_coordinate`, `split_u`, `split_v`, `sub`, `tangential_direction`, `tfi_mesh`, `to_bscurve_3d`, `to_bssurface_3d`, `translate`, `translated`, `unflat_knots`, `uniform_distrib_params`.

Énumérations (4) : `KnotsCalcMode` (`EQUALLY_SPACED`, `CHORD_LENGTH`, `CENTRIPETAL`), `SurfaceBound` (`U_START`, `V_START`, `V_END`, `U_END`), `SurfaceSide` (`u_min`, `u_max`, `v_min`, `v_max`), `entity_type` (`BSCfunction`, `Line`, `SurfaceOfRevolution`, `BSCurve`, `BSCurveRational`, `BSSurface`, `BSSurfaceRational`, `CurveTrimmed`, `CurveComposite`, `Curve2dOffset`, `CurveOnSurface`).

Constantes : aucune (`__version__` mis à part). Les tolérances de `gbs/gbsconstants.h` ne sont pas exposées.

Sous-modules : `gbs.brep` (49 classes, 67 fonctions, 8 énumérations ; hors périmètre) et `gbs.intersect` (classes `CurveCurveHit2d/3d`, `CurveCurveResult2d/3d`, `CurveOverlap`, `CurveSurfaceHit`, `CurveSurfacePortion`, `CurveSurfaceResult`, `IntersectionCurve`, `SurfaceSurfaceHit`, `SurfaceSurfaceResult` ; fonctions `curves`, `curve_surface`, `surfaces`).

Docstrings (heuristique : une ligne de texte au-delà des signatures que pybind11 génère) :

| Module | Docstring de module | Classes avec / sans | Fonctions avec / sans | Méthodes et propriétés publiques avec / sans |
|---|---|---|---|---|
| `gbs` (hors sous-modules) | non | 11 / 72 | 106 / 20 | 337 / 69 |
| `gbs.intersect` | oui | 7 / 4 | 3 / 0 | 1 / 51 |
| `gbs.brep` | oui | 28 / 21 | 54 / 13 | 66 / 169 |

- Classes de `gbs` documentées : `ConicalSurface`, `CurveJoin2d`, `CurveJoin3d`, `CylindricalSurface`, `EllipseCurve`, `LineCurve`, `OffsetSurface`, `Plane`, `SphericalSurface`, `SurfaceJoin3d`, `ToroidalSurface`. Aucune classe B-spline (`BSCurve*`, `BSSurface*`) n'a de docstring de classe.
- Fonctions de `gbs` sans texte : `adim`, `build_poles`, `discretize_surface_unif`, `dist`, `extention_to_curve`, `make_curve3d_actor`, `make_points`, `make_shared`, `make_surf3d_actor`, `max_coordinate`, `min_coordinate`, `msh_curves_set`, `neg`, `norm`, `plot_curves`, `plot_curves_2d`, `plot_surfaces`, `scale`, `scaled`, `solve_coordinate`.
- Qualité non mesurée : beaucoup de docstrings sont d'une ligne (« CN interpolation », « Add points/vector »). `mult` porte la docstring « Add points/vector » (`python/gbsbind.cpp:108-111`).
- Les signatures générées sont longues (`collections.abc.Sequence[typing.Annotated[...]]`) : peu lisibles telles quelles dans une doc par autodoc.

#### 4.3 Sources de la branche contre module installé

Méthode : noms littéraux de `X.def("...")` et `py::class_/enum_<...>(X, "...")` dans `python/*.cpp|.h`, comparés à l'introspection. Les noms composés (§ 4.1) ne sont pas comparés un à un.

Présents dans les sources, absents du module installé (**module installé en retard** : `.so` du 2026-11-19, liaisons ajoutées du 21 au 23 nov) :
- Hors BREP : `fill_n_sided`, `Ribbon`, `GuideSphere`, `NSidedOptions`, `NSidedSurface` (`python/gbsBindSurfaceTools.cpp:61-100`, commits 858af3c du 2026-11-21 et suivants).
- BREP : `BlendLaw`, `BlendPoint`, `BlendVariation`, `BlendSection`, `SectionKind`, `BlendPiece`, `BlendLune`, `BlendCrease`, `Setback`, `chamfer_angle`, `chamfer_angle_geometry`, `fillet_chordal`, `fillet_chordal_geometry` (`python/gbsBindBrepOps.cpp:337-539`).
- Faux positifs (code commenté ou fichier hors cible) : `__add__`, `__mult__`, `shr_BSCurve2d`, `len_curv`, `len_curv_fast`, `to_bscurverational_3d`, `interpolate_cn_1d/2d/3d`, `interpolate_function`.

Présents dans le module installé, absents des sources : aucun repéré. Les seuls noms sans littéral correspondant sont les noms composés (suffixes de dimension) et, côté `brep`, 28 noms déclarés par des aides (`declare_explore`, identifiants).

Conséquence : tout exemple de doc sur `fill_n_sided` ou sur les congés du palier 7 échouera avec le module actuellement installé. Il faut reconstruire et réinstaller `pygbs` avant de générer la doc Python ou d'exécuter des exemples. Le `vistaplot.py` installé est aussi l'ancienne version (`jupyter_backend='pythreejs'` par défaut, 7256 o contre 7567 o dans les sources).

#### 4.4 Modules d'accompagnement

| Module | Import | Fichier installé | Dépendances | Contenu |
|---|---|---|---|---|
| `pygbs.vistaplot` | OK | `site-packages/pygbs/vistaplot.py` (en retard sur les sources) | pyvista, numpy | `lines_from_points`, `vtk_col_name_to_hex`, `add_bscurve_control_polygon`, `add_points`, `mesh_curves`, `add_curves_to_plotter`, `plot_curves`, `mesh_surfaces`, `add_surfaces_to_plotter`, `plot_surfaces`, `mesh_to_polydata`, `plot_mesh` |
| `pygbs.plotlyplot` | OK | `site-packages/pygbs/plotlyplot.py` | plotly | `pts2d_to_xy`, `xy_from_pt2d`, `xy_from_crv_eval`, `plot_curve_curvature`, `add_bs_curve_to_fig`, `plot_bs_curve_2d` (courbes 2D seulement) |
| `pygbs.vtkplot` | OK | `site-packages/pygbs/vtkplot.py` | vtk (`vtkmodules`) | `make_sgrid_actor`, `render_actors` (fenêtre interactive bloquante) |
| `pygbs.bsCurveEditor` | OK | `site-packages/pygbs/bsCurveEditor.py` | numpy, ipywidgets | classe `BsCurveEditor` ; importée par `pygbs/__init__.py`, donc **`import pygbs` exige ipywidgets** |

Le module compilé expose aussi son propre rendu VTK bloquant : `gbs.plot_curves`, `gbs.plot_curves_2d`, `gbs.plot_surfaces`, `gbs.make_actor`, `gbs.make_curve3d_actor`, `gbs.make_surf3d_actor`, `gbs.make_structuredgrid`. Homonymie : `gbs.plot_curves` (VTK, bloquant) et `pygbs.vistaplot.plot_curves` (PyVista).

---

### 5. Infrastructure de doc et CI

#### 5.1 Sphinx et Doxygen (`docs/`)

- `docs/conf.py` (75 l.) : projet « GBS », copyright « 2020, SSG AERO S.A.S. », version lue dans `CMakeLists.txt` (`project(gbs VERSION ...)`). Extensions : `breathe`, `sphinx.ext.intersphinx`, `sphinx.ext.autodoc`, `sphinx.ext.mathjax`, `sphinx.ext.viewcode`, `sphinx_rtd_theme`. Thème : `sphinx_rtd_theme`. `breathe_projects = {"GBS": "../docs/xml/"}`. `templates_path = ['_templates']`, `html_static_path = ['_static']` : **ces deux dossiers n'existent pas**. Branche Read the Docs : `cd ../doxygen; doxygen` : **ce dossier n'existe pas** et il n'y a pas de `.readthedocs.yaml`.
- Pas de `myst_parser` : les 96 notes Markdown de `docs/sources/design/` ne sont pas dans la doc construite. Pas de `nbsphinx` ni `myst_nb` : les notebooks non plus. Pas de `piccolo_theme` sur cette branche. `autodoc` est chargé mais aucune directive `automodule` n'existe : **aucune doc de l'API Python n'est générée**.
- `docs/index.rst` (182 l.) : un `toctree` avec la seule page `sources/examples/index`, puis des `doxygenfile` à plat. Pour le cœur géométrique : `bscbuild.h`, `bssurf.h`, `bscurve.h`, `bselementary.h`, `primitives.h`, `minimize.h`, `bssanalysis.h`, les fichiers de `intersect/`. Le reste est BREP et STEP. **Absents** : `basisfunctions.ixx`, `knotsfunctions.ixx`, `bscinterp.h`, `bssinterp.h`, `bscapprox.h`, `bssapprox.h`, `bsctools.h`, `bsstools.h`, `bscanalysis.h`, `bssbuild.h`, `loft/`, `offsets.h`, `curveoffset.h`, `extrema.h`, `transform.h`, `nsided.h`, `movingframe.h`, `bssjoin.h`, `quadrature.h`, `curvebreaks.h`, les types de courbes (`curveline.h`, `curvecircle.h`, ...), `gbs-mesh`, `gbs-io` hors STEP. Plusieurs `doxygenfile` portent un nom nu ambigu (`offset.h`, `geometry.h`, `writer.h`, `model.h`).
- `docs/Doxyfile` (2608 l., gabarit Doxygen 1.8.20 ; Doxygen 1.18.0 dans l'env) : `INPUT = ../gbs ../gbs-brep ../gbs-io/step`, `RECURSIVE = YES`, `EXCLUDE` vide, `EXCLUDE_PATTERNS = */doc/* */recipe/* */tests/* */build/* */.*/*`, `FILE_PATTERNS` par défaut (contient `*.ixx`, `*.h`, `*.md`, `*.py`). `EXTRACT_ALL = YES`, `EXTRACT_PRIVATE = NO`, `EXTRACT_STATIC = NO`, `GENERATE_HTML = YES` (`html`), `GENERATE_XML = YES` (`xml`), `GENERATE_LATEX = NO`, `USE_MATHJAX = NO`, `HAVE_DOT = NO`, `MACRO_EXPANSION = NO`, `PREDEFINED` vide, `BUILTIN_STL_SUPPORT = NO`, `JAVADOC_AUTOBRIEF = NO`, `WARN_IF_UNDOCUMENTED = YES`, `PROJECT_NUMBER` vide, `OUTPUT_DIRECTORY` vide (sorties dans `docs/html` et `docs/xml`, dans l'arbre des sources). Hors entrée : `gbs-mesh`, `gbs-io` hors STEP, `gbs-render`, `gbs-occt`, `inc/`. Comme `gbs/` est pris récursivement, tout sous-dossier de `gbs/` hors périmètre de la doc publique serait pris aussi : prévoir un `EXCLUDE`.
- `docs/CMakeLists.txt` (26 l.) : `find_package(Doxygen REQUIRED)`, cible `Doxygen` (lance `doxygen Doxyfile` dans `docs/`), `find_package(Sphinx REQUIRED)` (`cmake/FindSphinx.cmake` : cherche `sphinx-build`), cible `Sphinx` (`sphinx-build -b html -Dbreathe_projects.GBS=<docs>/xml <docs> <build>/docs/docs/sphinx`). Les deux cibles sont `ALL`. La cible `Sphinx` ne dépend pas de la cible `Doxygen` (ordre non garanti).
- Option `GBS_BUILD_DOC` (`CMakeLists.txt:152`, OFF) : `add_subdirectory(docs)` (l. 392-394). La CI la met à OFF partout.
- `docs/requirements.txt` : une ligne, `breathe`. Ni sphinx, ni thème.
- `docs/Makefile`, `docs/make.bat` : gabarits `sphinx-quickstart`.
- Dernière modification de `docs/conf.py`, `docs/Doxyfile`, `docs/index.rst` : 2026-11-04.

#### 5.2 Exemples (`docs/sources/examples/`) et notebooks

- `index.rst` (31 l.) : décrit `booleans.ipynb`, `meshing.ipynb`, `gallery.py`, `gbs_examples.py`. Tout est BREP.
- `gbs_examples.py` (~1100 l.) : module partagé. Conventions de rendu à reprendre : `import pygbs.gbs as gbs`, `brep = gbs.brep` ; cas décrits par des dataclasses (`Case`, `SweepCase`, `ThickCase`, `BlendCase`, `FilletCase`, `OffsetCase`) rangées dans des listes (`CASES`, `SWEEPS`, `THICK`, `BLENDS`, `FILLETS`, `OFFSETS`) ; `PALETTE` (une couleur par face), `SHADE = dict(smooth_shading=False, interpolation="phong")` (normales exactes), `edge_lines` (arêtes en noir, coutures et arêtes dégénérées omises), `face_polydata`, `add_shape`, `plot_case(..., off_screen=False, window_size=(1600, 450))`. Contient aussi des géométries réutilisables hors BREP : `circle`, `naca_thickness`, `blade_foil`, `paraboloid_surface`, `wavy_surface`.
- `gallery.py` (~270 l.) : `python gallery.py --out gallery`. Pour chaque cas : `pv.Plotter(off_screen=True, window_size=(800, 600))`, `screenshot` en PNG, puis `gallery.md` (tableau : image, nombre de faces, volume, validité, fermeture, temps). Sections : booléens, balayages, solides épais, décalages, congés, maillages. Sous Linux sans écran : `xvfb-run -a`.
- **Aucun exemple ni aucune image de galerie pour la géométrie hors BREP** (courbes, surfaces, interpolation, approximation, loft, Gordon, décalages de courbes).
- `docs/sources/theory/` : quatre notebooks, sans sorties enregistrées, sans image, non référencés par `index.rst`, non exécutés par la CI ni par `test_notebooks.py` :
  - `loft.ipynb` (2023-11-20, 21 cellules) : démonstration mathématique du loft, système linéaire, exemple ; `pygbs.vistaplot`.
  - `gordon.ipynb` (2023-11-27, 13 cellules) : réseau bidirectionnel de courbes ; `gbs.loftbs`, `build_poles`.
  - `continuity.ipynb` (2024-09-17, 10 cellules) : raccord C3, jonction, contrôle de courbure ; `pygbs.plotlyplot`.
  - `foils_param.ipynb` (2024-09-17, 7 cellules) : approximation de profils, tolérances ; `gbs.approx`, `interpolate_cn`.
  Les fonctions `gbs.*` qu'ils appellent existent toutes dans le module installé. Ils n'ont pas été exécutés : leur état réel est inconnu (antérieurs aux ruptures de v0.5.0 à v0.7.1).
- `gbs-render/examples/` : `vtk_render.cpp`, `vtk_interaction.cpp` (option `GBS_BUILD_EXAMPLES`, OFF). Non lus.
- `docs/sources/design/` : 96 notes Markdown, presque toutes BREP/STEP. Hors BREP repérées dans `index.rst` : `nlopt_removal.md`, `nelder_mead.md`, `base_utilities.md`, `export_knot_cleanup.md`.

#### 5.3 CI (`.github/workflows/ci.yml`, 443 l.)

Déclencheurs : `push` et `pull_request` sur `master` et `dev`, `workflow_dispatch`. Annulation des passes en cours par référence.

Tâche `build-and-test` (matrice, `fail-fast: false`, 60 min) :

| Plate-forme | Compilateur | Particularités |
|---|---|---|
| `ubuntu-latest`, Python 3.13 | clang (conda : `clangxx`, `clang-tools`, `llvm-tools`, `lld`) | xvfb ; galerie |
| `windows-latest`, Python 3.13 | clang (conda) | |
| `windows-latest`, Python 3.13 | MSVC (`cl`) | `-DGBS_HEAVY_COMPILE_JOBS=2`, 4 tâches |
| `macos-latest` (arm64), Python 3.13 | AppleClang | `-DGBS_HEAVY_COMPILE_JOBS=1`, 2 tâches |

- Environnement micromamba (canaux conda-forge et ssg-aero) : python, cmake ≥ 3.28, ninja, pybind11, vtk, eigen ≥ 3.3.9, libboost, libboost-devel, rapidjson, tbb, tbb-devel, doctest, libiges, numpy, pyvista, pythreejs, pytest, pytest-timeout, nbclient, ipykernel. Ni scipy, ni plotly, ni sphinx, ni doxygen.
- Configuration : Release, `GBS_BUILD_TESTS=ON`, `GBS_USE_PYTHON_BINDINGS=ON`, `GBS_USE_RENDER=ON`, `GBS_BUILD_STUBS=OFF`, `GBS_USE_OCCT_UTILS=OFF`, `GBS_USE_CUDA=OFF`, `GBS_USE_MODULES=OFF`, **`GBS_BUILD_DOC=OFF`**.
- Étapes : build, `cmake --install`, `ctest`, `pytest python/tests/ -v --timeout=120 -ra` avec `PYVISTA_OFF_SCREEN=true` (sous `xvfb-run` sur Linux).
- Ce qui touche la doc ou les exemples : sur Linux seulement, `xvfb-run -a python docs/sources/examples/gallery.py --out gallery`, puis publication du dossier comme artefact `gallery` (`if-no-files-found: error`). Les tests `test_examples.py` et `test_notebooks.py` tournent sur toutes les plates-formes (notebooks sautés sur Windows en CI).
- **Aucune étape ne construit Sphinx ou Doxygen, aucune ne publie de documentation** (pas de GitHub Pages, pas de Read the Docs configuré).

Tâche `occt` (Ubuntu, clang, matrice OCCT 8 et OCCT 7) : `GBS_USE_OCCT_UTILS=ON`, bindings OFF, cible `gbs-occt_tests`, `ctest --test-dir build/gbs-occt`.

Plates-formes non couvertes : macOS Intel (le `News.md` v0.5.0 l'annonce « non-blocking », la matrice actuelle ne la contient plus) ; gcc (annoncé en 2022, absent de la CI ; `README` ne le liste pas).

Coût : environ 30 min par poussée.

#### 5.4 Tests Python liés aux exemples

- `python/tests/conftest.py` (65 l.) : sans la variable `GBS_TEST_PLOT_ON`, neutralise les entrées bloquantes (`gbs.plot_curves`, `plot_curves_2d`, `plot_surfaces`, `pygbs.vtkplot.render_actors`, `pyvista.Plotter.show`). En CI ou avec `PYVISTA_OFF_SCREEN` : PyVista hors écran, affichage toujours coupé ; sur Windows en CI le rendu est sauté (pas de contexte OpenGL). Équivalent C++ : `TEST_PLOT_ON`.
- `python/tests/test_examples.py` (~140 l.) : importe `gbs_examples` par `sys.path` ; `test_primitives` (volumes à 1e-3), `test_boolean_cases` (validité, maillage fermé, `fuse + common = a + b` à 5e-3), `test_nurbs_contact_like_primitives`, `test_sweeps` (volumes par Pappus), `test_offsets`, `test_thick`, `test_fillets`, `test_blends`. `KNOWN_LIMITS` est vide. Tout est BREP.
- `python/tests/test_notebooks.py` (25 l.) : exécute `booleans.ipynb` et `meshing.ipynb` par `nbclient` (délai 300 s, `GBS_NOTEBOOK_BACKEND=static`, `PYVISTA_OFF_SCREEN=true`) et refuse toute sortie d'erreur. Sauté si `nbformat` ou `nbclient` manque, et sur Windows en CI. Les notebooks de `docs/sources/theory/` n'y sont pas.
- `scripts/pytest_build_tree.sh` : lance pytest contre l'arbre de build (`build/pytree/pygbs`, liens symboliques) sans installer. Utile pour tester des exemples de doc sans toucher l'env.

#### 5.5 Outils présents dans `dev-3.13` (rien installé)

| Outil | Version | Outil | Version |
|---|---|---|---|
| sphinx | 8.2.3 | pyvista | 0.49.0 |
| breathe | 5.1.0 | vtk | 9.7.0 |
| myst-parser | 5.2.0 | matplotlib | 3.11.2 |
| piccolo-theme | 0.24.0 | plotly | 7.1.0 |
| sphinx-rtd-theme | 3.1.0 | nbconvert | 7.17.1 |
| doxygen | 1.18.0 | nbclient / nbformat | 0.11.0 / 5.11.1 |
| numpy / scipy | 2.5.3 / 1.18.1 | ipykernel / jupyterlab | 7.3.0 / 4.6.4 |
| pytest | 9.1.1 | ipywidgets / pythreejs | 8.1.9 / 2.4.2 |
| pybind11 | 3.1.0 | occt | 8.0.1 |

Absents : `myst-nb`, `nbsphinx`, `exhale`, `furo`, `trame` (cité par `examples/index.rst` pour les vues interactives), `geomdl`, `pybind11-stubgen` (requis par `GBS_BUILD_STUBS=ON`, valeur par défaut), `sphinx-gallery`.

---

### 6. Constats pour le plan

Limites franches
1. **Pas de doc publique construite aujourd'hui.** `GBS_BUILD_DOC` est OFF partout, la CI ne construit ni Sphinx ni Doxygen, `conf.py` pointe sur des dossiers absents (`_static`, `_templates`, `../doxygen`), `requirements.txt` ne contient que `breathe`, pas de `.readthedocs.yaml`. La chaîne n'a probablement pas tourné depuis longtemps : à valider par un premier build à blanc avant tout contenu.
2. **La doc actuelle ne couvre presque rien du cœur géométrique** : trois en-têtes B-spline dans `index.rst` (`bscbuild.h`, `bssurf.h`, `bscurve.h`), aucun pour l'interpolation, l'approximation, les nœuds, le loft, les décalages, les extrema. Aucune page narrative, aucune API Python.
3. **Aucune illustration reproductible hors BREP.** Les 8 images du README sont des captures de 2020-2022 sans script. La galerie (`gallery.py`) ne rend que du BREP. Pour respecter « rendus réels », il faut une galerie géométrique (courbes, surfaces, interpolation, approximation, loft, Gordon, décalages) sur le modèle de `gbs_examples.py` + `gallery.py` + test pytest.
4. **Parallélisme absent sur macOS.** `GBS_PAR_EXEC` est vide sur libc++ d'Apple (`gbs/execution.h`), y compris dans le paquet conda-forge osx. Les gains « 12 à 30× OCCT » et « 2 à 21× » sont des chiffres Linux 64 fils. La doc doit le dire à côté de chaque chiffre.
5. **Tous les chiffres de performance datent de juin 2026, Linux x86-64, 64 fils, OCCT 8.0.0.** Aucun n'a été rejoué après v0.6.0 (retrait de NLopt, C++23) ni sur arm64. Les rapports de couverture sont de la même époque.
6. **Points où gbs perd, à ne pas masquer** : élévation de degré (OCCT 1,84× plus rapide, copie comprise) ; évaluation Python en lot (scipy 1,6 à 2,4× plus rapide) ; approximation Python à 800 points (résultat brut : scipy devant, rapport : pygbs devant).
7. **Lacunes d'algorithmes dites dans `NURBS_AUDIT.md`** : A2.4, A2.5, A3.4 non implémentés ; pas de moindres carrés pondérés ; pas de surface balayée du livre, de Coons, de « swung ». Repli récursif O(2^p) au-delà du degré 24, non testé.

Incohérences à corriger en même temps que la doc
8. `ReadMe.md:42` : `gbs.interpolate_cn_3d_d` n'existe pas (remplacer par `gbs.interpolate_cn`), pas d'`import`. Options CMake décrites à l'envers (`GBS_USE_PYTHON_BINDINGS` et `GBS_BUILD_TESTS` sont ON par défaut). VTK et libiges sont obligatoires pour les bindings, pas optionnels. Pas de licence, pas de lien vers la doc.
9. `bench/NURBS_AUDIT.md` : numéros de ligne périmés, § 10.3 dit « open » alors que corrigé en v0.5.0, `bezier_poles` (A5.6) absent. C'est pourtant la meilleure table « algorithme → fonction » du dépôt : à reprendre après revérification, pas telle quelle.
10. `News.md` : aucune note entre octobre 2022 et la v0.5.0 ; v0.6.0 a deux blocs de nouveautés ; macOS Intel annoncé en CI mais absent de la matrice ; gcc annoncé en 2022, plus testé. Plusieurs entrées marquées **Results change** / **Breaking** (v0.5.0 loft, v0.6.0 extrema et NLopt, v0.7.1 `make_range`, nœuds de `loft` et d'`approx`) : matière pour une page « migration ».
11. Images : 3 orphelines (`GBSstructure.png`, `NURBS_circle_arc.gif`, `curves_on_surf.png`), 2 utilisées par `News.md` seul. `GBSstructure.png` (schéma de structure, non ouvert) pourrait servir à une page d'architecture si elle est encore juste.
12. Fautes dans des noms publics Python : `extention_to_curve`, `extention_to_point` (à côté de `extended_to_curve`, `extended_to_point`), `build_derivate`, `adim`, `gordonbs`/`loftbs` à côté de `loft`. Doublons : `scale`/`scaled`, `rotate`/`rotated`, `move_to_*`/`moved_to_*`, `gbs.plot_curves` (VTK bloquant) contre `vistaplot.plot_curves`. À trancher par les lots concernés.

Module Python
13. **Le `pygbs` installé est en retard sur la branche** (`.so` du 19 nov ; manquent `fill_n_sided`, `Ribbon`, `GuideSphere`, `NSidedOptions`, `NSidedSurface` et les liaisons BREP du palier 7 ; `vistaplot.py` ancien). Première étape du chantier : reconstruire et réinstaller, ou travailler avec `scripts/pytest_build_tree.sh`.
14. Structure plate : 213 noms dans `gbs`, deux sous-modules seulement. Une doc par autodoc brut serait illisible : prévoir un regroupement manuel par thème (`autosummary` avec listes écrites à la main).
15. Docstrings : 106 fonctions sur 126 ont un texte, mais souvent d'une ligne ; 11 classes sur 83 ; aucune classe B-spline n'a de docstring ; pas de docstring de module pour `gbs`. Les signatures pybind11 sont verbeuses. Pas de stubs `.pyi` installés.
16. `import pygbs` exige ipywidgets (via `bsCurveEditor`) et le module compilé exige VTK : à dire dans la page d'installation, et à prendre en compte si la doc est construite sur un service externe.

Infrastructure
17. Outils disponibles localement pour une chaîne moderne : sphinx 8.2.3, breathe 5.1.0, myst-parser 5.2.0, piccolo-theme 0.24.0, doxygen 1.18.0, pyvista 0.49.0, plotly, matplotlib, nbconvert/nbclient. Manquent `myst-nb`/`nbsphinx` (notebooks dans Sphinx) et `trame`. Une doc BREP existe sur la branche `docs/brep-guide` (thème Piccolo, exemples testés), non poussée et en retard sur master : la doc géométrique devrait reprendre ses conventions plutôt que le `conf.py` de cette branche (thème RTD). Non vérifié ici (branche non lue).
18. Modèle à suivre pour les exemples : `gbs_examples.py` (cas en dataclasses) + `gallery.py` (PNG hors écran + `gallery.md`) + `test_examples.py` (chaque cas reste valide) + `test_notebooks.py` (notebooks exécutés). La CI ne rend la galerie que sur Linux ; une galerie géométrique ajouterait du temps à une CI de ~30 min : la rendre légère ou la limiter à Linux.
19. Les quatre notebooks de `docs/sources/theory/` (loft, Gordon, continuité, profils) sont une base de pages « théorie » et de figures, mais sans sorties, hors CI, datés de 2023-2024 : à réexécuter et à faire entrer dans `test_notebooks.py` avant de s'y fier.
20. Doxygen : `INPUT` exclut `gbs-mesh`, `gbs-io` hors STEP, `gbs-render` ; `EXTRACT_ALL = YES` sort aussi les espaces `detail` ; `USE_MATHJAX = NO` ; sorties écrites dans l'arbre des sources (`docs/html`, `docs/xml` ; le `.gitignore` racine ne contient aucune règle pour `docs/`). À régler avant de générer.

Figures candidates (toutes à produire, aucune n'existe sous forme reproductible)
- Fonctions de base et effet d'une insertion de nœud ou d'une élévation de degré (polygone de contrôle avant/après).
- Arc de cercle NURBS avec ses poids (remplacerait `NURBS_circle_arc.gif`).
- Interpolation selon `KnotsCalcMode` (trois courbes sur les mêmes points) ; approximation d'un profil avec tolérance (reprise de `foils_param.ipynb`).
- Loft et Gordon (reprise des notebooks), loft à épine.
- Peigne de courbure (`curvature_comb`) et raccord C3 (`continuity.ipynb`).
- Courbes de temps tirées des tableaux de `bench/` (évaluation selon le degré avant/après, interpolation selon N), avec la mention de la machine.

Non vérifié ou non lu en entier
- Aucun banc compilé ni lancé ; la compilabilité sur macOS arm64 est une lecture des sources et des en-têtes de la libc++, pas un essai.
- `bench/*.cpp` : en-têtes et points d'entrée lus, pas le corps complet. `bench/PARALLEL_AUDIT.md`, `COMPILE_AUDIT.md`, `COVERAGE_AUDIT.md` lus avec les lignes coupées à 400-600 caractères.
- `News.md` : entrées BREP et STEP lues par leur en-tête seulement.
- `gbs_examples.py`, `gallery.py`, `gbsbind.cpp`, `Doxyfile` : structure et options clés, pas chaque ligne.
- Images non ouvertes. Notebooks non exécutés. Signatures des exemples BREP du README non vérifiées.
- Le compte des docstrings repose sur une heuristique (texte au-delà des lignes de signature).
