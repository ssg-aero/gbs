# Plan de la documentation du noyau BREP

| | |
|---|---|
| Objet | Plan de la documentation publique du noyau BREP : documentation technique et guide d'utilisation illustré |
| Base | `brep_doc_inventory.md` (même dossier), établi sur `origin/master` au commit c88445f |
| Branche | `docs/brep-guide`, créée depuis `origin/master`, non poussée ; réunie le 2026-11-24 avec la géométrie dans `docs/guide`, la branche unique de la documentation |
| Statut | Validé le 2026-11-23 : recommandations du § 7 retenues ; question 13 sans réponse (« non vérifié »). Rédigé le 2026-11-23 : toutes les pages du § 3, exemples testés (`python/tests/test_doc_examples.py`, cible C++ `tests_doc_examples`), construction Sphinx à 3 avertissements, tous de la géométrie (`index.rst`, clauses `requires` de `bssurf.h` et `bscurve.h`) |

## 1. Périmètre

Documenté : tout `gbs-brep/`, le maillage de formes, l'import et l'export (STEP, IGES, STL,
OBJ), les bindings Python `gbs.brep` correspondants, et `gbs.fill_n_sided` parce que les
raccords de sommet en dépendent.

Non documenté ici, sauf là où le BREP en dépend directement : les NURBS, l'interpolation,
l'approximation, les intersections de bas niveau (`gbs/intersect`), `gbs-occt`, `gbs-render`.
Les pages renverront aux fonctions d'intersection que le BREP appelle, sans les décrire.

La PR #241 (chanfreins variables) est documentée comme « en cours de revue », dans un encadré
séparé, avec l'API annoncée. Les pages de master ne la supposent pas.

## 2. Format et langue

**Format recommandé : MyST Markdown** (`myst-parser`), parce que toutes les notes du projet sont
en Markdown et que MyST accepte les directives Sphinx (`{eval-rst}`, `{doxygenfile}`,
`{autofunction}`, admonitions, tableaux, maths). Alternative : reStructuredText, déjà utilisé par
`docs/index.rst`, qui n'ajoute aucune dépendance mais oblige à tout récrire en rst.

**Langue recommandée : l'anglais** pour la doc publiée, comme `docs/index.rst`, le README,
`News.md` et les docstrings Python. Les notes de conception françaises restent les sources ; les
pages y renvoient par lien GitHub. Ce choix revient à Sébastien (question 2).

## 3. Arborescence proposée

```
docs/
  index.rst                      toctree : guide BREP, concepts, architecture, limites, référence, exemples existants
  conf.py                        + myst_parser ; exclude_patterns pour sources/design (notes françaises, dont ce plan)
  requirements.txt               sphinx, breathe, myst-parser, piccolo_theme
  sources/brep/
    index.md                     page d'accueil du noyau : ce qu'il fait, cible de qualité, état, organisation
    guide/                       guide d'utilisation (Python d'abord, C++ au chapitre 12)
      01_getting_started.md
      02_building_shapes.md
      03_exploring.md
      04_checking_and_editing.md
      05_sweeps.md
      06_booleans_sections.md
      07_offsets_and_thick.md
      08_fillets_and_chamfers.md
      09_n_sided_filling.md
      10_meshing.md
      11_data_exchange.md
      12_cpp.md
    concepts/                    documentation technique : les notions
      data_model.md
      orientation.md
      pcurves.md
      tolerances.md
      invariants_and_errors.md
    architecture/                documentation technique : comment chaque thème fonctionne
      builders_and_sewing.md
      booleans.md
      sweeps_and_offsets.md
      fillets.md
      meshing.md
      data_exchange.md
    limits.md                    limites connues, avec leur statut face à la cible
    reference/
      cpp.md                     référence C++ par thème (breathe)
      python.md                  référence Python par thème (autodoc de pygbs)
    examples/                    scripts exécutables d'où viennent toutes les figures
      _common.py                 primitives (box, cylinder…), rendu pyvista hors écran, sortie PNG
      getting_started.py, building.py, … (un script par chapitre du guide)
      render_all.py              rend toutes les figures : python render_all.py --out ../images
      cpp/                       exemples C++ compilés et testés
    images/                      PNG commités
```

## 4. Chapitres

Chaque chapitre du guide suit le même ordre : ce qu'on veut faire, l'exemple complet, le
résultat rendu, les options, les erreurs possibles, les limites, les liens vers le concept,
l'architecture et la référence. Les figures sont des rendus pyvista réels des formes
construites par le script du chapitre (une couleur par face, arêtes du BREP en noir, coutures
non tracées), au format de `gallery.py`. Les tracés 2D (espace (u, v), courbes) sont faits avec
matplotlib, déjà dépendance de pyvista.

### 4.1 Guide d'utilisation

| Chapitre | Contenu | Exemples | Figures à rendre |
|---|---|---|---|
| 1. Getting started | Installation (`conda install -c conda-forge gbs`, `import pygbs.gbs as gbs`), le modèle, une boîte par prisme d'une face plane (il n'y a pas de `make_box`), `check`, volume, maillage, rendu, écriture STEP | `getting_started.py` | la boîte rendue ; son maillage |
| 2. Building shapes | Sommets, arêtes (courbe bornée, deux points, deux sommets, dégénérée), `make_wire` et `make_wire_ordered`, faces naturelles (couture du cylindre, pôles de la sphère, sommet du cône), faces découpées par un wire, avec trous, depuis des pcurves, `sew`, `sewn_shell`, `make_solid` (cavités), `make_compound` ; les cinq solides élémentaires par prisme et révolution | `building.py` | faces naturelles avec couture et arêtes dégénérées en couleur ; face trouée et ses pcurves dans (u, v) ; six faces cousues puis le solide ; les cinq solides élémentaires |
| 3. Exploring | `explore_*`, `TopologyIndex`, `free_edges`, `is_closed`, `is_manifold`, `is_orientable`, `bounding_box`, `signed_volume`, `surface_closure`, noms, id externes, unités, instances | `exploring.py` | coque ouverte, arêtes libres en rouge ; faces d'un solide lu en STEP colorées par type de surface |
| 4. Checking and editing | `check` et son rapport (une forme cassée exprès), `SewReport`, `split_edge`, `reverse`, `Placement` et `copy_shape`, `compact`, `append` | `editing.py` | motif de copies placées ; rapport de `check` reproduit en texte |
| 5. Sweeps | `make_prism`, `make_revolution` (arête → face, wire → coque, face → solide, révolution partielle, trous → cavités), `make_pipe` (repères, coins refusés, approximation) | `sweeps.py` | plaque percée extrudée ; profil et solide de révolution ; coude, hélice, chemin fermé (cas de la galerie) |
| 6. Booleans, sections, splits | `fuse`, `cut`, `common`, `BooleanResult` (solides, origine des faces), `unify` ; contacts et faces confondues ; `classify` (point dans face, dans solide, face contre solide) ; `section` (par une forme, par un plan, wires) ; `split` (une face, une forme ; un solide reste un solide) | `booleans.py` | les trois opérations sur boîte et cylindre ; boîtes empilées avec et sans `unify` ; contours de sections planes d'une pièce ; faces découpées colorées ; nuage de points classés |
| 7. Offsets and thick solids | `offset_face`, `offset_solid` (arêtes vives, arêtes tangentes), `make_thick`, `unify_faces` | `offsets.py` | boîte décalée ; coupe évidée ; décalages d'une face B-spline (cas de la galerie) |
| 8. Fillets and chamfers | `fillet` à rayon constant, `chamfer` symétrique et dissymétrique, `fillet_geometry` et `chamfer_geometry` pour inspecter, `RadiusLaw` (linéaire, lisse), chaînes tangentes, coins (sphère), onglets, raccords de sommet, `setbacks`, refus et codes d'erreur ; encadré PR 241 | `fillets.py` | bloc en L ; boîte arrondie ; loi de rayon ; coin de trois rayons ; coin valise ; pied d'aube ; un refus expliqué |
| 9. N-sided filling | `fill_n_sided`, `Ribbon`, `NSidedOptions`, `GuideSphere`, son usage par les raccords de sommet | `nsided.py` | octant sans et avec sphère guide ; zébrures |
| 10. Meshing | `mesh`, `MeshOptions` (flèche, angle, plus petit angle, longueur), contenu du `Mesh` (triangles par face, normales par coin, `folded`, `open_sides`, volume), `write_stl`, `write_obj`, passage à pyvista | `meshing.py` | sphère à trois flèches ; cône avec et sans plus petit angle ; maillage d'un résultat booléen |
| 11. Data exchange | `read_step` (unités, rapport, `strict`, `max_tolerance`, assemblages, noms), `write_step` (AP214, AP242, assemblages, pièces partagées), IGES (`IgesWriter`, export d'une forme), OBJ polygonal | `exchange.py` | fichiers de `tests/in/step` rendus (assemblage, plaque en pouces, coude torique) ; aller-retour STEP |
| 12. Using the C++ API | En-têtes, `find_package(GBS)`, `Model<double>`, `BuildResult` (`std::expected`) et `BuildErrc`, les exemples des chapitres 1, 6, 8, 10 et 11 en C++ | `cpp/*.cpp` | les mêmes figures, renvoyées |

### 4.2 Documentation technique

| Page | Contenu | Figures |
|---|---|---|
| Concepts : data model | `Model<T>` arène, identifiants typés, entités (`Vertex`, `Edge`, `CoEdge`, `Wire`, `Face`, `FaceUse`, `Shell`, `Solid`, `Compound`), partage, entités effacées et `compact`, attributs, instances | schéma des entités (SVG écrit à la main) |
| Concepts : orientation | Sens des co-arêtes et des usages de faces, sens des wires dans (u, v), coques vers l'extérieur, cavités vers l'intérieur, convention des résultats de booléens | face et ses wires dans (u, v) avec flèches (matplotlib) |
| Concepts : pcurves | Même paramètre que l'arête, SameParameter, coutures, arêtes dégénérées, pcurves exactes et approchées, `plane_pcurve` | pcurves d'une face de sphère et de cylindre dans (u, v) |
| Concepts : tolerances | 1e-6 par défaut, ordre sommet ≥ arête ≥ face, rayon de confusion 10 tol, tolérance d'approximation des pcurves, remontée des tolérances, unités | — |
| Concepts : invariants and errors | Ce que `check` vérifie exactement, garantie forte et retour arrière, `BuildErrc`, `BuildFailure`, `BRepError` en Python, quelles fonctions lèvent | tableau des codes |
| Architecture (6 pages) | Par thème, l'algorithme en étapes, ses décisions et leurs raisons, tirées des § « choix validés » et « revue de code » des notes, avec le lien vers chaque note | schémas d'étapes quand ils aident (booléens, congés) |
| Known limits | Une table par thème : la limite, sa source, son statut : sous la cible CATIA et SolidWorks, justifiée par « OCCT fait pareil » (marquée en dessous de la cible), au-dessus d'OCCT | — |
| Reference | C++ par thème (`doxygenfile` des en-têtes publics, espaces `*_detail` exclus) ; Python par thème (`autofunction`, `autoclass` de `pygbs.gbs.brep`) ; table des symboles C++ sans binding | — |

## 5. Infrastructure

1. **Outils de construction.** Installer dans `dev-3.13` : sphinx 8.2.3, breathe 5.1.0,
   myst-parser 5.2.0, sphinx_rtd_theme 3.1.0, doxygen 1.18.0. Le dry-run du 23 nov. ajoute 19
   paquets et n'en modifie aucun. `docs/requirements.txt` reçoit les quatre paquets Python. Ce
   sont des dépendances de construction de la doc seulement. Relecture du chapitre 1 (23 nov.) :
   thème Piccolo (`piccolo-theme` 0.24.0 sur conda-forge, seul paquet ajouté) à la place de
   sphinx_rtd_theme, colonne de contenu portée de 45rem à 64rem par `_static/custom.css`.
2. **Bindings à jour.** Le `pygbs` installé date du 19 nov. et n'a ni `fill_n_sided` ni les
   raccords de sommet. Je compile les bindings de master dans un dossier `build-doc` et les
   charge par `PYTHONPATH`, sans réinstaller le `pygbs` de l'environnement.
3. **`conf.py`.** Ajouter `myst_parser`, exclure `sources/design/**` (où vivent l'inventaire et ce plan),
   créer `_static` (avertissement actuel), corriger le chemin du Doxyfile pour Read
   the Docs (`../doxygen` n'existe pas).
4. **`Doxyfile`.** Ajouter `gbs-io/iges.h`, `iges_brep.h`, `mesh_writer.h`, `obj.h`, `files.h` à
   `INPUT` ; exclure les espaces `*_detail` et `detail` de la référence.
5. **Figures.** `render_all.py` exécute les scripts d'exemple et écrit les PNG dans
   `sources/brep/images`, 1200 × 800 (largeur de la colonne), quantifiées en 256 couleurs avec
   Pillow (20 à 80 Ko par image, une cinquantaine d'images, 2 à 3 Mo en tout).
6. **Tests des exemples.** `python/tests/test_doc_examples.py` exécute chaque script d'exemple
   sans rendu et vérifie ses assertions (validité, volumes), comme `test_examples.py` le fait
   pour la galerie. Les exemples C++ sont une cible doctest de `tests/`, lancée par ctest.
7. **Vérification.** Construction locale `sphinx-build -W` : aucun avertissement accepté.

## 6. Ordre de rédaction et estimation

L'ordre fait passer la chaîne complète (script, figure, page, construction) dès le premier
chapitre, puis traite chaque thème en une fois : guide, architecture et limites ensemble, pour
que chaque affirmation soit vérifiée une seule fois contre le code et les tests.

| Étape | Contenu | Heures de session |
|---|---|---|
| 0 | Infrastructure (§ 5.1 à 5.7), page d'accueil vide qui se construit | 3 |
| 1 | Accueil et chapitre 1 (chaîne complète validée) | 2 |
| 2 | Concepts (5 pages, 3 figures) | 5 |
| 3 | Chapitres 2 à 4 et architecture « builders and sewing » | 6 |
| 4 | Chapitres 5 et 6, architecture « booleans » | 7 |
| 5 | Chapitres 7 et 10, architectures « sweeps and offsets » et « meshing » | 5 |
| 6 | Chapitres 8 et 9, architecture « fillets », encadré PR 241 | 7 |
| 7 | Chapitre 11 et architecture « data exchange » | 4 |
| 8 | Chapitre 12 et exemples C++ compilés et testés | 5 |
| 9 | Page des limites connues, consolidée | 2 |
| 10 | Référence C++ et Python | 4 |
| 11 | Relecture, construction sans avertissement, tailles des images | 3 |
| | **Total** | **53** |

Je commite à la fin de chaque étape. Je m'arrête pour une relecture après l'étape 1, pour que le
ton, la mise en page et le style des figures soient validés avant d'en produire cinquante.

## 7. Questions ouvertes

1. **Format.** MyST Markdown ou reStructuredText ? Je recommande MyST, pour écrire comme les
   notes et garder les directives Sphinx.
2. **Langue.** Anglais ou français pour la doc publiée ? Je recommande l'anglais, la langue du
   README, de `News.md`, de `docs/index.rst` et des docstrings.
3. **Documents de travail.** `inventory.md` et `plan.md` restent-ils dans `docs/sources/brep/`,
   exclus de la construction, ou vont-ils dans `docs/sources/design/` avec les autres notes
   françaises ? Je recommande `docs/sources/design/` (`brep_doc_inventory.md`,
   `brep_doc_plan.md`) une fois le plan validé.
4. **Figures.** PNG commités (environ 3 Mo) ou rendus à la construction de la doc ? Je
   recommande de les commiter : la construction n'a alors besoin ni de VTK ni d'écran, et un
   test garde les scripts valides.
5. **Référence Python.** Autodoc de `pygbs` (la construction de la doc doit importer le module)
   ou pages générées par un script et commitées ? Je recommande l'autodoc par thème, avec la
   liste explicite des noms, pour qu'un nom renommé fasse un avertissement.
6. **Référence C++.** `doxygenfile` par en-tête, espaces `detail` exclus, ou une directive par
   symbole ? Je recommande `doxygenfile` : breathe gère mal les surcharges de templates
   symbole par symbole.
7. **Exemples C++ et Python dans la CI.** Les exemples C++ en cible doctest de `tests/` et
   `test_doc_examples.py` dans `python/tests/` seront compilés et lancés sur toutes les
   plates-formes une fois la branche fusionnée. Est-ce acceptable ? Je le recommande, c'est ce
   qui garde la doc juste.
8. **Corrections hors doc.** Commentaire de `boolean.h` (l. 28-29), docstring Python de
   `gbs.brep.boolean`, phrase de `docs/sources/examples/index.rst` qui dit les notebooks non
   exécutés, statuts « À valider » de `brep6_pr01` à `pr03`. Je les corrige dans cette branche,
   en commits séparés et en commentaires seulement, ou je les laisse à une PR de code ? Je
   recommande de les corriger ici, la branche partira avec une PR de code.
9. **Lacunes des bindings.** Une quarantaine de symboles ne sont pas exposés en Python
   (`SweepOptions.approx_tol` pour les prismes, sept fonctions d'`unify.h`, les options
   `intersect`…). Je les documente tels quels, listés dans la référence, sans toucher aux
   bindings ? Je le recommande ; les exposer est une PR de code.
10. **PR 241.** Encadré « en cours de revue » au chapitre 8 avec l'API annoncée, mis à jour
    après sa fusion ? Je le recommande.
11. **Notes de conception.** Liens GitHub vers `docs/sources/design/` plutôt que leur inclusion
    dans la construction ? Je le recommande : elles sont en français et datées par endroits.
12. **Publication.** La doc n'est publiée nulle part et la CI ne la construit pas. Faut-il
    préparer une publication (Read the Docs ou GitHub Pages) ? Je recommande de corriger
    seulement `conf.py` ici et de décider de la publication à part, une tâche CI de plus
    coûtant du temps à chaque poussée.
13. **Trois chanfreins à un coin.** gbs s'arrête en un point sans facette, OCCT pose une face
    triangulaire. La note dit le comportement de CATIA et SolidWorks non vérifié. Sais-tu ce
    qu'ils font ? Sans réponse, la page des limites le dira « non vérifié ».
14. **Outils.** J'installe les cinq paquets de construction dans `dev-3.13` (19 paquets
    nouveaux, aucun modifié) ? Je le recommande.
