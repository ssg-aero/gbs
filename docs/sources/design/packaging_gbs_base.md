# Paquet : gbs sans VTK (`gbs-base`)

| | |
|---|---|
| PR | branche `integration/gbs-base` (sur master 4e1fde7c) |
| Étapes | 1. cette PR, dans gbs (code, tests, CI) ; 1 bis. la 3D avec plotly (§ 5.1, fait sur la même branche, lot 4) ; 2. recette conda-forge à deux sorties, avec la release suivante (essayée en local, § 5.2) ; 3. hors gbs (yams, canal ssg-aero) |
| Fichiers prévus | `CMakeLists.txt`, `cmake/GbsConfig.cmake.in`, `gbs-render/CMakeLists.txt`, `python/CMakeLists.txt`, `python/gbsbind.cpp`, `python/gbsbindmesh.cpp`, `python/gbsbindrender.cpp`, `python/__init__.py`, `python/render/` (nouveau), `python/vtkplot.py`, `python/vistaplot.py`, `python/plotlyplot.py`, `python/tests/conftest.py` et les tests de rendu, `tests/CMakeLists.txt` et les tests C++ qui tracent, `gbs-mesh/tests/CMakeLists.txt`, `.github/workflows/ci.yml`, `.github/workflows/build-part.yml`, `News.md`, le guide (installation, tracés), cette note |
| Statut | § 9 validé le 2026-12-26 |

## 1. Le besoin

Un utilisateur (CoSApp Turbo, sous Windows) ne peut pas installer gbs à côté de
ses outils :

* `mamba create -n gbs python=3.12 cosapp gbs yams -c ssg-aero` donne gbs 0.4.3
  et 513 Mo à télécharger ;
* installer gbs dans un environnement existant rétrograde matplotlib et pandas,
  et retire Cantera.

Résolutions mesurées sous Windows (win-64, Python 3.12, priorité stricte des
canaux, 2026-12-16) :

| Demande | gbs obtenu | Paquets | Téléchargement |
|---|---|---|---|
| `cosapp gbs yams -c ssg-aero -c conda-forge` | 0.4.3 (ssg-aero) | 271 | 513 Mo |
| `cosapp gbs yams -c conda-forge -c ssg-aero` | 0.4.5.4 | 283 | 540 Mo |
| `gbs -c conda-forge` | 0.8.0 | 251 | 477 Mo |
| `vtk-base=9.7.2` seul | — | 130 | 397 Mo |
| python, numpy, tbb, libiges, en-têtes Boost (ce qu'il faut à gbs sans VTK) | — | 36 | 181 Mo |
| les mêmes, avec cosapp, cantera et matplotlib | — | 143 | 318 Mo |

Trois causes, dont une seule tient à gbs :

1. **Le canal ssg-aero** s'arrête à gbs 0.4.3. En tête de la liste des canaux, il
   cache la 0.8.0 de conda-forge (priorité stricte). Hors de cette PR (étape 3).
2. **yams** (canal ssg-aero seulement) demande `gbs 0.4.2.*`, ou
   `gbs >=0.4.4a0` avec `vtk-io-ffmpeg` 9.6.1 exactement : il fige gbs en 0.4.x.
   Hors de cette PR (étape 3).
3. **VTK**, que gbs impose à l'installation. VTK pèse plus de 80 % du
   téléchargement de gbs ; il impose une version exacte de fmt (12.1 pour
   VTK 9.7.2) qui exclut Cantera 3.2 (fmt 12.0), et gbs, compilé contre VTK,
   impose VTK 9.7.2 exactement (`run_exports` de VTK). Les rétrogradations de
   matplotlib et pandas viennent de cette chaîne. **C'est l'objet de cette PR.**

## 2. Ce qui lie gbs à VTK

* **CMake** : `GBS_USE_RENDER` vaut OFF par défaut, mais il est forcé à ON dès
  que la liaison Python ou les tests sont construits (`CMakeLists.txt`, l. 321).
  `find_package(VTK ...)` est appelé sans condition.
* **Le module Python `pygbs.gbs`** est lié à VTK et à `gbs-render` :
  * `gbsbindrender.cpp` : `plot_curves`, `plot_curves_2d`, `plot_surfaces`,
    `make_actor` (sept surcharges : maillage BREP, courbes, surfaces, points),
    `make_curve3d_actor`, `make_surf3d_actor` ;
  * `gbsbindmesh.cpp` : `make_structuredgrid` (rend un `vtkStructuredGrid`) ;
  * `vtk_bind.h` : le convertisseur pybind11 des objets VTK, qui passe par
    `vtkPythonUtil` (le module Python de VTK, d'où la version exacte).
* **Le paquet Python** : `__init__.py` importe `BsCurveEditor`, donc
  ipywidgets, à chaque `import pygbs`. D'où jupyterlab et pythreejs dans les
  dépendances obligatoires. `vtkplot.py`, `vistaplot.py` et `plotlyplot.py`
  importent VTK, pyvista et plotly, mais seulement quand on les importe.
  `plotlyplot.py` n'utilise rien de VTK : il ne l'exige que parce que `pygbs.gbs`
  y est lié. `vistaplot.py` l'exige par pyvista, et par `mesh_surfaces`, qui passe
  par un acteur VTK (`gbs.make_surf3d_actor`).
* **Les tests C++** : `tests/CMakeLists.txt` et `gbs-mesh/tests/CMakeLists.txt`
  lient tous les tests à `gbs-render`. 22 fichiers incluent un en-tête de
  `gbs-render` : 19 pour un tracé désactivé (16 sous `#ifdef TEST_PLOT_ON`, 3
  sous `if (PLOT_ON)` avec `PLOT_ON = false`, donc compilé), 2 sans appel actif
  (appels en commentaire : `tests_bscbuild.cpp`, `tests_extrema.cpp`), et
  `tests_brep_mesh.cpp`, qui teste vraiment `make_actor` d'un maillage
  (l. 740 à 765).
* **La géométrie, le BREP, le maillage, l'IGES et le STEP** n'ont aucun lien avec
  VTK.

Les utilisateurs C++ du rendu existent : yams lie `GBS::render` dans son module
Python (son cœur `yams::api` n'en a pas besoin), et les applications de tbs aussi.
Le rendu C++ doit donc rester disponible, dans le paquet complet.

## 3. Le principe

Deux paquets, sur le modèle de conda-forge (`matplotlib-base`/`matplotlib`,
`vtk-base`/`vtk`) :

* **`gbs-base`** : la bibliothèque C++ (en-têtes, `gbs-brep`, `gbs-io`,
  `gbs-mesh`) et `pygbs` sans rendu. Dépendances à l'exécution : python, numpy,
  tbb, libiges, `libboost-headers`, eigen-abi. Pas de VTK, ni pyvista, ni
  Jupyter. **Plotly y est facultatif** : `mamba install gbs-base plotly` donne les
  tracés plotly sans VTK (§ 7.3).
* **`gbs`** : `gbs-base`, plus `gbs-render`, le module Python du rendu, pyvista,
  plotly, pythreejs et ipywidgets. Ce qu'installe `gbs` aujourd'hui, sans
  jupyterlab (§ 7.2).

Qui installe `gbs` aujourd'hui ne voit aucune différence : mêmes noms, mêmes
fonctions. Qui n'a pas besoin des tracés de VTK installe `gbs-base`.

**Aucune rupture d'API** (aucune avant la v1.0) : `gbs.plot_curves`,
`gbs.make_actor`, `gbs.make_structuredgrid` et les autres restent accessibles
sous leur nom actuel (§ 4.2), comme `pygbs.vtkplot`, `pygbs.vistaplot` et
`pygbs.plotlyplot`. Leur place d'avenir est un paquet public, `pygbs.render`,
avec un sous-module par moteur de tracé ; les anciens noms deviennent des
renvois, retirés à la v1.0 (à noter dans la liste de la v1.0, issue #94).

## 4. La PR (étape 1)

### 4.1 CMake

* `GBS_USE_RENDER` n'est plus forcé par la liaison Python ni par les tests ; il
  garde sa valeur. **Son défaut passe à ON** pour qu'une construction sans option
  reste ce qu'elle est (§ 9, point 1).
  * **Un ancien dossier de construction** garde OFF dans son cache (l'ancien
    défaut) : sans précaution, il perdrait le rendu en silence. Une entrée de
    l'ancienne version se reconnaît à son aide (« Enable rendering module ») ;
    elle est remise à ON, avec un avertissement si elle valait OFF. Un
    `-DGBS_USE_RENDER=OFF` explicite, même à la première reconfiguration d'un
    ancien dossier, reste respecté : CMake remplace alors l'aide de l'entrée.
  * Un message de configuration dit toujours si le rendu est construit.
* `find_package(VTK ...)` et `cmake/GbsVtkFmt.cmake` passent sous
  `if(GBS_USE_RENDER)`.
* **Deux modules Python compilés** :
  * `pygbs.gbs` (cible `pygbs`, sortie `gbs`) : toutes les sources sauf le rendu ;
    plus de `${VTK_LIBRARIES}`, de `gbs-render` ni de `vtk_module_autoinit` ;
  * `pygbs._render` (nouvelle cible `pygbs_render`, sortie `_render`), construit
    si `GBS_USE_RENDER` : `gbsbindrender.cpp` et la partie VTK de
    `gbsbindmesh.cpp` (`make_structuredgrid`), avec `vtk_bind.h`. Il a besoin des
    types de gbs (`Curve`, `Surface`, `brep::Mesh`) enregistrés par `pygbs.gbs` :
    il l'importe au chargement (`py::module_::import("pygbs.gbs")`), et pybind11
    retrouve les types entre modules de la même version.
* **La config CMake installée** : le rendu sort de l'ensemble d'export
  `GbsTargets` pour un ensemble à lui, `GbsRenderTargets`.
  `GBSConfig.cmake` cherche VTK et inclut `GBSRenderTargets.cmake` seulement si
  ce fichier est installé. Une seule passe CMake peut ainsi produire les deux
  paquets : `gbs-base` ne livre pas ce fichier, et `find_package(GBS)` n'y
  cherche pas VTK. `GBS::render` reste la cible des utilisateurs C++ (yams, tbs).

### 4.2 Le paquet Python

* **`pygbs.render`** (nouveau, dossier `python/render/`) : un sous-module par
  moteur, chacun n'important que le sien.

  | Sous-module | Contenu | Dépend de |
  |---|---|---|
  | `pygbs.render.plotly` | `plotlyplot.py` : courbes 2D et courbure ; courbes, surfaces et maillages BREP en 3D (§ 5.1) | plotly |
  | `pygbs.render.pyvista` | `vistaplot.py` | pyvista, donc VTK, et `pygbs._render` pour les surfaces |
  | `pygbs.render.vtk` | les fonctions de `pygbs._render`, et `vtkplot.py` | VTK, `pygbs._render` |

  `import pygbs.render` ne charge aucun moteur et n'expose aucune fonction de
  tracé : `plot_curves` existe pour VTK et pour pyvista, avec des signatures
  différentes. On choisit donc son moteur en l'important.
* **Moteur absent** : l'`ImportError` dit quoi installer. Pour plotly :
  « installez le paquet `plotly` ». Pour pyvista : « installez le paquet `gbs`
  (et non `gbs-base`), ou tracez avec `pygbs.render.plotly` ». Pour VTK, deux
  cas distincts :
  * `pygbs._render` absent (`gbs-base`) : « installez le paquet `gbs` (et non
    `gbs-base`), ou tracez avec `pygbs.render.plotly` » ;
  * `pygbs._render` présent, mais VTK ne se charge pas : installation cassée, le
    message le dit et donne l'erreur d'origine (chaînée par `from`).
* `pygbs.render.pyvista` n'importe `pygbs.render.vtk` qu'à l'appel de
  `mesh_surfaces` : ses autres fonctions n'ont besoin que de pyvista.
* **Pas de bascule d'un moteur à l'autre** : `gbs.plot_curves` ouvre une fenêtre
  VTK, plotly rend une figure. Sans VTK, l'appel échoue avec le message ci-dessus
  plutôt que de rendre autre chose que ce qui est documenté.
* **Les renvois dans `pygbs.gbs`** : `__init__.py` donne à l'objet module
  `pygbs.gbs` un `__getattr__` (PEP 562, valable pour un module compilé). Pour un
  nom du rendu, il importe `pygbs.render.vtk` et rend sa fonction, qui garde sa
  signature et son aide. VTK n'est donc chargé qu'au premier usage, et
  `from pygbs.gbs import plot_curves` marche aussi. Le renvoi ne met rien en
  cache dans `pygbs.gbs` et ne rappelle jamais `getattr(gbs, …)` : pas de
  récursion, et un nom qui n'est pas du rendu lève l'`AttributeError` habituelle.
* **`dir(gbs)` et `from pygbs.gbs import *`** : `pygbs.gbs` reçoit un `__dir__`
  et un `__all__` qui contiennent toujours les noms du rendu, avec ou sans lui
  (`__all__` : les noms publics du module compilé et les sept noms du rendu).
  * Avec le rendu, `import *` lit chaque nom par le renvoi : il charge VTK, comme
    avant, et donne les vraies fonctions. `import pygbs.gbs` seul ne le charge
    pas.
  * Sans le rendu, `import *` marche et donne, pour les noms du rendu, les
    fonctions qui lèvent l'`ImportError` à l'appel (ci-dessous).

  Sans le rendu, le renvoi rend une fonction qui lève l'`ImportError` ci-dessus
  **quand on l'appelle**, pas quand on la lit. Ainsi `hasattr(gbs, "plot_curves")`
  reste vrai (le `conftest.py` des tests s'en sert) et l'erreur arrive à
  l'endroit où l'on trace. Ces fonctions portent le nom, le module
  (`pygbs.gbs`) et une aide qui dit quoi installer.
* **Signatures et aides** : les fonctions du rendu sont les mêmes objets
  pybind11 qu'avant, définis par le même code dans `pygbs._render` ; surcharges
  et aides sont identiques. Seule différence : la surcharge maillage de
  `make_actor` affiche maintenant `pygbs.gbs.brep.Mesh` au lieu de
  `gbs::brep::Mesh<double>`, parce que `pygbs._render` importe `pygbs.gbs` avant
  de définir ses fonctions (le type est donc connu de pybind11).
* **Les anciens modules** `pygbs.plotlyplot`, `pygbs.vistaplot` et
  `pygbs.vtkplot` deviennent des alias : **le même objet module** que le
  sous-module de `pygbs.render`, pas une copie de ses noms. Remplacer une fonction
  par l'ancien nom (`conftest.py` le fait pour `vtkplot.render_actors`) agit donc
  aussi sur le nouveau.
* `__init__.py` ne charge plus `BsCurveEditor` à l'import, mais à la demande
  (`__getattr__` du paquet `pygbs`). `import pygbs` n'importe ni ipywidgets ni
  VTK. Sans ipywidgets (`gbs-base`), `BsCurveEditor` et son module sortent du
  `__all__` et du `dir()` de `pygbs` : `from pygbs import *` marche, et les outils
  qui lisent chaque nom de `dir()` (stubgen) ne l'importent pas.
* Sans le rendu, le premier échec du chargement de `pygbs.render.vtk` est gardé :
  les noms suivants rendent la fonction qui lève sans retenter l'import ; son
  appel le retente. Avec le rendu, rien n'est gardé dans `pygbs.gbs`, pour que
  remplacer une fonction de `pygbs.render.vtk` la remplace aussi sous l'ancien
  nom.
* **Installation** : `python/CMakeLists.txt` n'installe aujourd'hui que les `*.py`
  à la racine de `python/` ; il doit installer aussi `python/render/`. Les fichiers
  Python des trois moteurs et `bsCurveEditor.py` sont livrés par `gbs-base` ;
  seul le module compilé `pygbs._render` est propre à `gbs` (§ 9, point 3).
* **Les stubs** (`GBS_BUILD_STUBS`, cible `pygbs_stubs`, avec la liaison Python) :
  `pybind11-stubgen` importe `pygbs` d'une copie du paquet faite dans le dossier
  de construction (ses fichiers Python et les modules compilés qui viennent
  d'être construits), plus d'un `pygbs` installé. Avec le rendu, il reçoit
  `pygbs._render pygbs`, dans cet ordre : lire les noms du rendu de `pygbs.gbs`
  importe `pygbs._render`, ce qui changeait le dictionnaire de `pygbs` pendant
  que stubgen le parcourait. Il écrit alors `pygbs/_render.pyi`, et
  `pygbs/gbs/__init__.pyi` ré-exporte de lui-même les noms du rendu
  (`from pygbs._render import plot_curves`, …, par le `__all__` de `pygbs.gbs`) :
  l'autocomplétion et les vérificateurs de types les trouvent toujours. Sans le
  rendu, `gbs/__init__.pyi` les garde, comme fonctions de `pygbs.gbs`.

### 4.3 Les tests C++

* Un en-tête de test, `testing/plot.h` : avec le rendu (`GBS_TESTS_RENDER`,
  défini par CMake quand `GBS_USE_RENDER`), il inclut `gbs-render` ; sans, il
  déclare des `gbs::plot(...)` qui ne font rien. Les 19 fichiers qui tracent
  sous `TEST_PLOT_ON`/`PLOT_ON` l'incluent à la place de `gbs-render`. Les
  2 fichiers sans appel actif perdent leur inclusion.
* Le cas de `tests_brep_mesh.cpp` qui teste `make_actor` passe dans un fichier à
  lui, `tests/tests_render.cpp`, construit seulement avec le rendu.
* `tests/CMakeLists.txt` et `gbs-mesh/tests/CMakeLists.txt` ne lient
  `gbs-render`, VTK et `vtk_module_autoinit` que si `GBS_USE_RENDER`.

### 4.4 Les tests Python

* Un marqueur `render` (déclaré dans `conftest.py`) : un test marqué est sauté,
  avec sa raison (le message « `pygbs._render` absent » ci-dessus), si le rendu
  ne se charge pas. Le marqueur ne vise que VTK : les cas qui ne tracent qu'avec
  plotly restent exécutés sans lui. Au cas par cas :
  * marqués : les deux cas VTK de `test_brep_mesh.py` et `test_notebooks.py`
    (les cahiers importent pyvista) ;
  * `test_json.py` et les deux cas de `test_mesh.py` sautent la partie qui fait
    des acteurs par `pytest.importorskip("pygbs.render.vtk")`, placé juste avant :
    leur partie numérique reste exécutée sans le rendu ;
  * les chapitres du guide dont la vérification trace avec pyvista (`meshing`
    dans `test_doc_examples.py`, comme `plotting` dans
    `test_doc_geometry_examples.py`) sautent sans pyvista ;
  * non marqués : `test_BSCinterp.py` (ses tracés sont neutralisés par
    `conftest.py` ; le marquer sauterait ses vérifications numériques),
    `test_BSSurface.py` (ses imports de pyvista étaient inutiles, retirés) et
    `test_shaping.py` (il ne trace pas avec VTK).
* `conftest.py` neutralise les fenêtres par tous les noms : `gbs.plot_*`, les
  fonctions de `pygbs.render.vtk` (`plot_curves`, `plot_curves_2d`,
  `plot_surfaces`, `render_actors`) et, par l'alias, celles de `pygbs.vtkplot`.
* Un test nouveau, toujours exécuté, `test_no_render.py`. Il lance ses imports
  dans un processus à part : `conftest.py` charge pyvista et remplace
  `gbs.plot_curves`, ce qui fausserait le résultat.
  * `import pygbs.gbs` et `import pygbs.render` ne chargent pas `vtkmodules`,
    `pyvista`, `plotly` ni `ipywidgets` (`sys.modules`) ;
  * `pygbs.render.plotly` trace une courbe 2D sans charger `vtkmodules` ;
  * `pygbs.plotlyplot is pygbs.render.plotly`, et de même pour les deux autres
    quand leur moteur est là ;
  * sans le rendu : `gbs.plot_curves` existe et son appel lève l'`ImportError`
    qui nomme le paquet `gbs` ;
  * avec le rendu : `gbs.plot_curves is pygbs.render.vtk.plot_curves`, et
    `dir`, `__all__` et `import *` donnent les noms du rendu ;
  * rendu présent mais VTK introuvable : le message d'installation cassée, avec
    l'erreur d'origine ;
  * `BsCurveEditor` se charge à la demande.

  L'absence d'un module est simulée dans le processus fils par un chercheur de
  `sys.meta_path` qui le refuse ; le test vérifie aussi que le `pygbs` importé
  est celui des tests (pas un ancien `pygbs` de l'environnement).

### 4.5 La CI

* Le job `ubuntu-gcc` (PR 294) se construit **sans VTK** : `-DGBS_USE_RENDER=OFF`,
  et un environnement sans `vtk`, `pyvista` ni `pythreejs`, mais **avec plotly**,
  pour y tester `pygbs.render.plotly` sans VTK. Pour cela,
  `build-part.yml` reçoit une entrée `render` (vrai par défaut) qui retire ces
  paquets de la liste. Ce job prouve à chaque PR que le cœur se construit et passe
  ses tests sans VTK, sans job de plus ; le rendu reste testé sous clang, macOS
  et Windows.
* **plotly dans tous les jobs** (lot 4) : les jobs avec le rendu l'installent
  aussi, pour que `test_plotly_3d` et le chapitre `plotting` tournent sous
  Windows, macOS et clang, et pas seulement dans `ubuntu-gcc`.
* **Le découpage en parties** (`ci_parts.py plan`) lit `GBS_USE_RENDER` dans le
  cache de CMake. Sans le rendu, `gbs-render`, `pygbs_render` et
  `tests/tests_render.cpp` ne sont pas exigés (ils l'étaient : le plan
  s'arrêtait). Les liaisons forment un groupe, `pygbs`, `pygbs_render` et
  `gbs-render`, toujours dans la partie 1, celle qui installe et lance pytest :
  `pygbs` ne lie plus `gbs-render`, et sans ce groupe l'installation de la
  partie 1 aurait échoué. Le groupe pèse ce que pesait `pygbs`.
* **Une garde** dans `build-part.yml`, après l'installation de la partie des
  liaisons : un job construit avec le rendu échoue si `pygbs._render` ne se
  charge pas, pour que les tests `render` ne soient jamais sautés partout sans
  que rien n'échoue ; un job sans le rendu vérifie qu'il est absent.
* La galerie demande le rendu (pyvista) : elle n'est publiée que par un job qui
  l'a (le job clang ; `ubuntu-gcc` ne la publiait déjà pas). Le job OCCT
  construit les tests sans la liaison Python et sans option de rendu : le
  nouveau défaut (ON) lui donne le rendu, comme le forçage d'avant, avec VTK
  dans son environnement. Rien ne change pour lui.
* Le contrôle final (`ci_parts.py check`) ne change pas : il compare les cibles
  de la configuration, que chaque partie lit de la même façon.
* **Ce qui déclenche la CI** : un push sur `master` ou `dev`, une PR vers
  `master` ou `dev`, le passage hebdomadaire, ou un lancement à la main
  (`workflow_dispatch`, sur n'importe quelle branche qui contient le workflow).
  Un push sur une autre branche, `integration/gbs-base` comprise, ne la lance
  pas.

### 4.6 Documentation

* Guide, installation : `gbs-base` ou `gbs`, et ce qui manque sans le rendu.
* Guide, tracés (`15_plotting.md`) : les trois moteurs de `pygbs.render`, ce que
  chacun trace et demande d'installer, et les anciens noms qui restent.
* `News.md` : une entrée (prochaine version mineure).
* La référence Python documente les modules de tracé sous leurs noms de
  `pygbs.render` : autodoc ne garde que les membres dont le module est celui
  documenté, et sous les anciens noms (des alias) les sections seraient vides.
* Le chapitre `plotting` du guide n'exige plus que Plotly : sa partie PyVista
  est sautée, avec un message, sans PyVista. Il s'exécute donc sans VTK.

## 5. Les étapes suivantes (hors de cette PR)

### 5.1 La 3D avec plotly (étape 1 bis) — fait

Fait sur la branche `integration/gbs-base` (lot 4), en Python seulement ; ni VTK
ni pyvista ne sont chargés (test en sous-processus qui les refuse).

* **Discrétisation commune** : `pygbs.render.surface_grid(srf, nu=30, nv=30)`,
  sans moteur de tracé, donne les points (u d'abord, bornes du domaine
  comprises), les normales de gbs (`discretize_surface_with_normals`) et les
  triangles, deux par cellule, dans l'ordre de l'acteur VTK. Les surfaces du plan
  (`Surface2d`) y sont à `z = 0`, de normale `(0, 0, 1)`.
* **`pygbs.render.plotly`**, par paires nommées comme dans `pygbs.render.pyvista` :
  `add_curves_to_fig` / `plot_curves` (`Scatter3d`, points de
  `deviation_based_params`, comme `vistaplot.mesh_curves`),
  `add_surfaces_to_fig` / `plot_surfaces` (`Surface` sur la grille commune),
  `add_mesh_to_fig` / `plot_mesh` (`Mesh3d`), plus `add_bscurve_control_polygon`
  et `add_points`. Couleurs (`col_lst`, `def_col`), opacité, noms pour la
  légende ; les fonctions rendent la figure sans l'afficher. Les premiers
  arguments sont ceux de pyvista, dans le même ordre ; les suivants sont nommés
  seulement (après `*`). Un objet seul ou tout itérable ; une couleur ou un nom
  seul pour un objet.
* **Scène** : axes à la même échelle, et la pièce entière dans la vue, même plate
  ou allongée. `aspectmode="data"` (première version) normalise la boîte à un
  volume 1 et la caméra par défaut de plotly, faite pour une boîte de côté au plus
  1, coupait la plaque 4 × 3 × 0,5 (rapport 2,20 / 1,65 / 0,28). La boîte est
  maintenant celle des points (ou des bornes posées sur les axes), son plus grand
  côté 1 (`aspectmode="manual"`, plus petit côté 1e-3 pour une pièce sans
  épaisseur) ; la caméra n'est pas touchée. Elle est recalculée à chaque ajout,
  sur une figure faite par ces fonctions comme sur une figure de l'utilisateur
  sans réglage. Une scène réglée par l'utilisateur (autre `aspectmode`, autre
  `aspectratio`) est gardée, sa caméra aussi ; la règle se décide sans état
  caché : la boîte est « à nous » si elle est vide ou égale à celle qu'on
  calculerait avant l'ajout. `fit_axes(fig)` refait la boîte après des
  changements faits à la main.
* **Normales** : plotly (7.3) n'accepte pas de normales ; il les calcule à partir
  des triangles. Pour garder vives les arêtes entre faces, comme les normales de
  gbs dans `vistaplot.mesh_to_polydata`, `plot_mesh` donne à chaque face du BREP
  ses propres points (`split_faces=True`, triangles de `mesh.triangles` dans leur
  ordre) ; `split_faces=False` passe `mesh.vertices` et `mesh.triangles` tels
  quels. `plot_surfaces` ne calcule pas de normales
  (`surface_grid(…, normals=False)`) : une surface sans normale en un point de la
  grille se trace.
* **`pygbs.render.pyvista` n'est pas changé** : `mesh_surfaces` garde l'acteur
  VTK, dont les résultats diffèrent de la grille commune. L'acteur passe par
  `vtkPolyDataNormals`, qui calcule ses normales en moyennant celles des
  triangles (écart jusqu'à 0,04 sur une B-spline de 7 × 5 points) et dédouble
  les points le long des arêtes vives (76 points au lieu de 35 pour une sphère de
  7 × 5, 60 pour un cylindre). Prendre la grille changerait les points et les
  normales de ses résultats.
* **Taille** (§ 8, la 3D avec plotly) : plotly convient jusqu'à environ 1e5 triangles ; à partir de
  quelques 1e5, le guide conseille PyVista ou VTK.
* **Versions de plotly** : les tests passent avec plotly 5.0.0 et 7.3.0 (et, à la
  vérification, 5.24.1, 6.0.0, 6.9.0). Aucune borne n'est écrite ; la recette
  peut demander `plotly >=5`.
* **Laissé** : pas de stub pour `pygbs.render.plotly` (stubgen ne traite que les
  modules compilés ; les vérificateurs de types lisent le `.py`).

### 5.2 Recette conda-forge (étape 2, avec la release suivante)

Essayée le 2026-12-26 avec rattler-build 0.82, en osx-arm64 et Python 3.13 sur un Mac,
avec une recette d'essai (`recipe/essai/`, version `0.8.2.dev1`) et un workflow win-64
(`.github/workflows/trial-packages.yml`), tous deux retirés avant master. Ce qui s'est
avéré :

* **Une construction, deux sorties.** Une sortie `staging` (`gbs-build`) compile, installe
  et lance ctest une seule fois, avec les options de la recette 0.8.1. Les deux paquets
  héritent de ses fichiers, puis les partagent par des motifs `files` :
  * `gbs` prend, sous le préfixe (`Library/` et `Lib/site-packages` sous Windows) :
    * `lib/libgbs-render*` (`Library/bin/gbs-render.dll` et `Library/lib/gbs-render.lib`) ;
    * `include/gbs/gbs-render/` et `include/gbs/inc/topology/halfEdgeMeshRender.h` ;
    * `lib/cmake/GBS/GBSRenderTargets*.cmake` et `GbsVtkFmt.cmake` ;
    * `site-packages/pygbs/_render*`.
  * `gbs-base` prend tout le reste.

  `--error-overlapping-files` et `--error-unused-staging-files` font de tout fichier en
  double ou oublié une erreur. Seul écart trouvé avec la liste prévue :
  `lib/gdk-pixbuf-2.0/2.10.0/loaders.cache`. Le script post-installation de gdk-pixbuf (une
  dépendance de VTK) l'écrit dans l'hôte, et aucun paquet ne le déclare : la sortie
  `staging` le prenait pour un fichier de gbs. Le script de construction l'efface. Pas de
  `.pyi` : la recette garde `GBS_BUILD_STUBS=FALSE`, comme la 0.8.1.
* **Dépendances de `gbs-base`.** `gbs-base` n'hérite pas des `run_exports` de la
  construction (`inherit: {from: gbs-build, run_exports: false}`). Il ignore aussi ceux
  de `vtk`, car l'hôte de la sortie `staging` est aussi le sien. Ses `build` et `host` à
  lui donnent libc++ (ou le runtime MSVC), `python_abi` et `eigen-abi`. TBB n'y est que
  sous Linux (`std::execution` de libstdc++) : sous macOS, rattler-build signalait une
  dépendance en trop. Il reste python, numpy, `libboost-headers` et libiges. En
  osx-arm64, `pygbs/gbs*.so` ne lie que libiges et libc++.
* **`gbs`** : les fichiers ci-dessus, `gbs-base ==0.8.2.dev1 <même build>`
  (`pin_subpackage(exact=True)`), pyvista >=0.49, plotly, pythreejs, ipywidgets, et les
  `run_exports` de la construction (`vtk-base 9.7.2`, tbb).
* **Boost** : `libboost-devel` reste dans `host`. Son `run_exports` est ignoré au niveau
  de la sortie `staging` : aucun des deux paquets ne dépend de `libboost`. Aucune
  bibliothèque de gbs ne lie Boost (`otool -L`). Un programme C++ qui utilise
  `GBSConfig.cmake` a besoin de `libboost-devel`, `eigen-abi-devel` et `tbb-devel`
  (find_dependency), comme avant.
* **Tests des sorties.**
  * `gbs-base` : rien de VTK dans l'environnement, un tracé 2D et un tracé 3D avec
    plotly, puis pytest : 321 passés, 7 sautés, ceux du rendu. Un programme C++ lie
    `GBS::gbs` ; `find_package(GBS)` n'y cherche pas VTK.
  * `gbs` : `pygbs._render`, `make_actor` par `pygbs.gbs` et les anciens modules, puis
    pytest comme la 0.8.1 : 322 passés. Un programme C++ fait un acteur avec `GBS::render`.
* **Tailles (osx-arm64, Python 3.13).**
  * `gbs-base` : 4,5 Mo compressé, 17 Mo installé. Ce total comprend 2,1 Mo de fichiers de
    test, que rattler-build range dans `etc/conda/test-files/`, comme ceux de la 0.8.1.
  * `gbs` : 0,6 Mo, dont 2,1 Mo installés de fichiers de test.
* **yams-turbo 0.2.2**, recette de yams telle quelle, construit contre ce `gbs` : ctest,
  pip check et pytest passent (15 passés, 2 xfail connus). Il dépend de
  `gbs >=0.8.2.dev1,<0.9`, puisque sa recette borne gbs à la version mineure. Comme son
  module lie `GBS::render`, il reste sur `gbs` (§ 5.3). Il tire `libboost 1.90` par son
  propre `libboost-devel`. Ce n'est plus un conflit possible avec gbs, qui ne borne plus
  Boost.
* **Environnements neufs depuis le canal local** (osx-arm64, Python 3.13) :
  * `gbs-base plotly cosapp cantera` : 87 paquets, aucun de VTK, pyvista ou gbs ;
  * `gbs yams-turbo` : 201 paquets.
* Retrait des patchs 0001 à 0003 de la 0.8.0, corrigés en amont par la PR 294 : la recette
  d'essai n'en a aucun.
* Reste à voir sous Windows : la construction et les tests win-64, et la même résolution
  avec cosapp et cantera (workflow d'essai).

* **Retour à une version d'avant** : `gbs` 0.8.1 contient les mêmes fichiers que
  `gbs-base`. Sans précaution, `install gbs=0.8.1` laisse `gbs-base` en place, et
  retirer ensuite `gbs-base` efface pygbs. `gbs-base` porte donc
  `run_constraints: gbs ==<sa version>` : ce retour est refusé, il faut d'abord
  retirer les deux paquets.

### 5.3 Hors gbs (étape 3)

* **yams** : son module Python lie `GBS::render`. Reconstruit sur gbs 0.8 et
  VTK 9.7, il dépend de `gbs` ; s'il voulait dépendre de `gbs-base`, son module
  devrait se découper de la même façon. À décider avec yams.
* **Canal ssg-aero** : retirer les gbs 0.1 à 0.4.3 (ou les marquer obsolètes)
  pour qu'il ne cache plus conda-forge.
* **Réponse à l'utilisateur** : `gbs-base` depuis conda-forge, sans
  `-c ssg-aero` en tête.

## 6. Ce qui ne change pas

* L'API C++ et l'API Python, noms et signatures.
* Le contenu de `GBS::render` et des en-têtes `gbs-render/`.
* Une construction sans option (`GBS_USE_RENDER` ON par défaut) : mêmes cibles,
  même config installée, à l'ensemble d'export du rendu près.

## 7. Choix et écarts

### 7.1 Renvois en Python plutôt qu'en C++

Des renvois écrits en C++ dans `pygbs.gbs` (`py::args`, `py::kwargs` transmis à
`pygbs._render`) perdraient les signatures, l'aide et les stubs, et le choix
entre les surcharges de `make_actor` se ferait plus loin, avec des messages
d'erreur moins clairs. Le `__getattr__` rend la fonction de pybind11 elle-même.

### 7.2 jupyterlab

jupyterlab est une application, pas une dépendance de bibliothèque : seul
`BsCurveEditor` a besoin d'ipywidgets. `gbs` dépendra d'ipywidgets ; qui veut
JupyterLab l'installe. Changement visible pour qui comptait sur gbs pour
l'apporter : à signaler dans `News.md`.

### 7.3 Plotly facultatif, sans troisième paquet

Résolutions sous Windows (win-64, Python 3.12, conda-forge, 2026-12-26 ; les
versions ont bougé depuis le § 1, d'où 196 Mo au lieu de 181) :

| Environnement | Paquets | Téléchargement | VTK |
|---|---|---|---|
| dépendances de `gbs-base` | 37 | 196 Mo | non |
| + plotly | 39 | 201 Mo | non |
| + plotly, cosapp, cantera, matplotlib | 146 | 324 Mo | non |
| + plotly, pyvista | 161 | 425 Mo | oui |

Plotly n'ajoute que 5 Mo et n'entre pas en conflit avec Cantera. Il reste pourtant
facultatif : le calcul n'en a pas besoin, et `gbs-base` garde ses dépendances au
strict nécessaire. Un paquet intermédiaire (`gbs-base` plus plotly) ne contiendrait
aucun fichier : une commande d'installation à deux noms suffit.

### 7.4 Écartés

* **Deux passes CMake** (une sans rendu pour `gbs-base`, une avec pour `gbs`) :
  double le temps de construction de la recette, déjà d'une à deux heures et
  demie par variante.
* **Un dépôt ou un paquet `gbs-render` à part** : le rendu suit les types de
  gbs de très près ; même version, même construction.
* **Retirer le rendu de gbs** : yams et tbs s'en servent.

## 8. Mesures

Mesuré le 2026-12-26 sur la branche (macOS arm64 pour les temps et les cas ;
résolutions par `micromamba create --dry-run --platform …`, conda-forge seul,
priorité stricte, index téléchargés le jour même ; pour win-64 avec
`CONDA_OVERRIDE_WIN=10.0.26100`, pour linux-64 avec `CONDA_OVERRIDE_GLIBC=2.28` :
depuis un Mac, le solveur donne sinon la version 0 aux paquets virtuels de ces
systèmes, ce qui écarte les paquets qui demandent une version de Windows ou de
glibc). Les dépendances de `gbs-base`
sont python, numpy, tbb, libiges, `libboost-headers` et eigen-abi ; celles de
`gbs` y ajoutent `vtk-base` 9.7.2, pyvista, pythreejs, ipywidgets et plotly.

**Résolutions** (paquets ; taille des archives à télécharger) :

| Environnement | win-64, py 3.12 | win-64, py 3.13 | linux-64, py 3.12 | linux-64, py 3.13 |
|---|---|---|---|---|
| `gbs-base` | 38 ; 196 Mo | 36 ; 196 Mo | 44 ; 93 Mo | 40 ; 94 Mo |
| `gbs-base` + plotly | 40 ; 201 Mo | 39 ; 201 Mo | 46 ; 97 Mo | 43 ; 99 Mo |
| `gbs-base` + plotly, cosapp, cantera, matplotlib, pandas | 146 ; 324 Mo | 144 ; 325 Mo | 194 ; 384 Mo | 191 ; 386 Mo |
| dépendances de `gbs` | 176 ; 428 Mo | 174 ; 428 Mo | 240 ; 372 Mo | 237 ; 374 Mo |

* Avec cosapp, cantera 3.2.0, matplotlib 3.11.2 et pandas 3.1.2 : ni VTK, ni
  rétrogradation.
* Pour comparaison, `gbs` 0.8.1 publié aujourd'hui (VTK 9.7.2, libboost 1.90) :
  sous win-64, 251 paquets et 476 Mo en Python 3.12, 249 et 476 Mo en 3.13 ;
  avec cosapp, cantera, matplotlib et pandas, 291 paquets et 463 Mo, cantera
  3.2.0 compris. Sous linux-64, 312 paquets et 415 Mo ; avec les mêmes, 339
  paquets et 566 Mo, cantera 3.2.0 compris. Le conflit de fmt du § 1 a disparu
  des deux côtés.
* **`import pygbs.gbs`** (médiane de 5, `perf_counter` autour de l'import) :
  138 ms à 4e1fde7c (VTK chargé), 10 ms avec le rendu, 10 ms sans.
* **Cas exécutés** :
  * ctest : 1351 avec le rendu, 1350 sans (le cas de `tests_render.cpp`) ;
  * pytest : 275 réussis avec le rendu ; 265 réussis et 10 sautés sans
    (VTK, pyvista et ipywidgets absents, plotly présent), chacun avec sa raison.
  * Référence 4e1fde7c : 265 réussis.
* Le temps de construction du job `ubuntu-gcc` sans VTK et ses nombres de cas
  sous Linux : à relever au premier passage de la CI, à comparer à la PR 294.

**La 3D avec plotly** (§ 5.1 ; Python 3.13, plotly 7.3, Chromium du volet de
navigateur de l'application, Apple M5 Max). Maillage BREP : le bloc à congés de
`plotting.py`, raffiné par `max_edge` ; surface : une sphère, grille n × n. Le
temps de rotation est celui d'un `relayout` de la caméra et de deux images ; il
est bruité dans ce volet (des valeurs isolées de 1 à 2 s, même à 1e4), seules
les valeurs typiques sont données.

| Triangles | Figure Python (créée, `to_json`, `write_html`) | JSON | Page autonome (plotly.js inclus) | Affichage | Mémoire JS | Rotation |
|---|---|---|---|---|---|---|
| maillage 9 842 | 0,02 s | 0,3 Mo | 5,0 Mo | 0,15 s | 170 Mo | ~15 ms |
| maillage 104 460 | 0,04 s | 3,7 Mo | 8,5 Mo | 0,18 s | 245 Mo | ~15 ms |
| maillage 1 029 346 | 0,4 s | 36 Mo | 41 Mo | 0,83 s | 420 Mo | 40 à 50 ms |
| surface 10 082 | 0,01 s | 0,3 Mo | 5,0 Mo | 0,15 s | 187 Mo | ~15 ms |
| surface 100 352 | 0,05 s | 2,6 Mo | 7,3 Mo | 0,22 s | 295 Mo | ~15 ms |
| surface 999 698 | 0,4 s | 26 Mo | 30 Mo | 0,79 s | 702 Mo | 95 à 120 ms |

Le coût est dans le navigateur et dans le poids de la figure (enregistrée dans le
notebook), pas dans Python. Seuil écrit dans le guide : plotly jusqu'à environ
1e5 triangles, PyVista ou VTK à partir de quelques 1e5.

## 9. Décisions (validées le 2026-12-26)

1. **Défaut de `GBS_USE_RENDER`** : ON, pour qu'une construction sans option ne
   change pas. OFF l'aurait rendu opt-in, ce qui cassait les constructions qui
   comptent dessus sans le dire.
2. **Le nom du paquet public et ses sous-modules** : `pygbs.render.plotly`,
   `pygbs.render.pyvista`, `pygbs.render.vtk`.
3. **Les fichiers Python des trois moteurs et `bsCurveEditor.py`** restent dans
   `gbs-base`, avec un message qui dit quoi installer ; ceux de VTK et de pyvista
   ne sont pas déplacés dans `gbs`.
4. **jupyterlab remplacé par ipywidgets** dans `gbs` (§ 7.2).
5. **Le job `ubuntu-gcc` sans VTK**, plutôt qu'un job de plus (§ 4.5).
6. **Calendrier** : l'étape 1 n'est pas cassante ; elle entre dans la prochaine
   version mineure, et la recette (étape 2) suit cette version.
7. **Plotly facultatif** dans `gbs-base` (§ 7.3), et non dépendance obligatoire.
8. **La 3D avec plotly dans une PR à part** (étape 1 bis, § 5.1), pour ne pas
   retarder le découplage.
