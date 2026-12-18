# Lecture IGES — conception

| | |
|---|---|
| Statut | **Réalisé** (branche `feat/iges-reader`, décembre 2026) : géométrie seule (v1) ; bilan au § 7 |
| Périmètre | Lecture de fichiers IGES 5.3 (forme ASCII à lignes fixes) vers des courbes, surfaces, surfaces découpées et points `gbs`, en NURBS exactes |
| Dépend de | `gbs/` (NURBS, `build_ellipse_arc`, `build_revolution`, `build_extrusion`, `join`, `unify_curves`), `gbs-io/real_format.h`, `gbs-io/files.h` |
| Hors périmètre | topologie BREP (186, 502 à 514), import vers `gbs::brep::Model`, écriture (l'écrivain libIGES existant `gbs-io/iges.h` est inchangé), forme binaire et forme compressée, annotations et dessins |

Ce document décrit *ce qui est lu*, *comment*, et les décisions prises, à la manière de
[step_reader.md](step_reader.md) pour STEP.

---

## 0. Résumé des décisions

| Sujet | Décision | Alternative écartée |
|---|---|---|
| Analyse du fichier | **analyseur maison**, header-only, C++23, sans dépendance (`gbs-io/iges/file.h`) | libIGES (lit mal les fichiers d'autres systèmes, abandonne sur la première entité inconnue), OCCT |
| Emplacement | `gbs-io/iges/` (`file.h`, `units.h`, `geometry.h`, `reader.h`), namespace `gbs::iges` | rattacher à `gbs-io/iges.h` (écrivain libIGES) |
| Résultat | **géométrie seule** : listes de courbes, surfaces, surfaces découpées (surface + contours) et points, chacun avec son entité d'origine (DE, type, forme, label, nom) | faces d'un `brep::Model` (prévu plus tard, § 8) |
| Géométrie | tout en **NURBS exactes** (`BSCurve`/`BSCurveRational`, `BSSurface`/`BSSurfaceRational`) ; polynomiale quand tous les poids sont égaux | classes analytiques |
| Unités | converties vers une unité cible, **millimètre** par défaut ; `model_scale` du Global rapporté, **non appliqué** | garder l'unité du fichier |
| Échecs | **import partiel** : `unsupported` (type ou forme non traduits), `failed` (entité illisible), `notes` (lue avec réserve), `ignored` (non géométrique, compté par type) ; option **stricte** : échec sur la première entité *supportée* illisible, un type non supporté reste au rapport | tout ou rien |
| 118 forme 0 | lue seulement entre deux segments (110), sinon **non supportée** (paramétrage en longueur d'arc non exact en NURBS) | approximation |
| Validation | fichiers générés par `tests/in/iges/make_test_files.py`, fichiers écrits par l'écrivain libIGES de gbs, et **comparaison avec le lecteur IGES d'OCCT** (`gbs-occt/tests/tests_iges_read_occt.cpp`) | fichiers tiers |

---

## 1. Couche syntaxique (`file.h`)

- Lignes de 80 colonnes, lettre de section en colonne 73 (S, G, D, P, T), numéro de séquence en 74-80.
  Fins de ligne LF, CRLF, ou CR seul quand le fichier n'a aucun LF ; BOM et `0x1A` (fin de fichier DOS)
  tolérés ; un fichier sans aucune fin de ligne est lu par enregistrements de 80 caractères. Ligne de 73 à 79
  colonnes : lue comme complétée de blancs ; de moins de 73 colonnes : **erreur** (pas de lettre de section, la
  ligne ne peut être classée — c'est le code qui fait foi, le commentaire de `file.h` a été aligné) ; de plus
  de 80 : avertissement. Ordre des sections imposé ; formes binaire (`B`) et compressée (`C`) refusées avec un
  message.
- Global : délimiteurs (`1H,` ou par défaut `,` et `;`), 26 champs typés ; champ vide = valeur par défaut de la
  norme (unité 1 = pouce). Un délimiteur ne peut être ni un blanc, ni un chiffre, ni l'un de `+ - . D E H`.
  `model_scale <= 0` ramené à 1 avec avertissement.
- Un nombre coupé par une fin de ligne (colonne 64 ou 72) est lu : les colonnes utiles des lignes sont
  concaténées. Le générateur de fichiers de test coupe entre les paramètres, comme les écrivains ; un test
  dédié (`tests_iges_file.number_cut_across_lines`) vérifie la tolérance du lecteur.
- `IgesFile::entities()` est une vue qui référence le fichier : il doit lui survivre
  (`for (auto e : parse_iges(t)->entities())` lit un temporaire détruit sans la P2718 de C++23).
- Directory Entry : 2 lignes de 18 champs de 8 colonnes ; statut en 4 paires de chiffres (blank, subordinate,
  use, hierarchy) ; label (colonnes 57-64 de la 2e ligne) et indice.
- Parameter Data : colonnes 1-64, pointeur arrière en 66-72 ; jetons entiers, réels (exposant `D` accepté,
  lecture indépendante de la locale via `io::parse_real`), chaînes Hollerith (qui peuvent couvrir plusieurs
  lignes), paramètres vides. Une erreur dans les paramètres invalide l'entité, pas le fichier.
- Chaque ligne P appartient à une seule entité : une plage de lignes P qui recouvre celle d'une entité
  précédente invalide l'entité (« overlap those of directory entry … »). Le texte lu est ainsi borné par la
  taille de la section (des plages qui se recouvrent rendraient la lecture quadratique).
- Terminate : comptes vérifiés (avertissements).
- Toute erreur fatale porte ligne, colonne et section (`IgesError`).

## 2. Entités lues (`geometry.h`)

| Type | Forme | Lecture |
|---|---|---|
| 100 arc de cercle | 0 | NURBS rationnelle exacte (`build_ellipse_arc`) ; cercle complet si |début − fin| ≤ 1e-6 · r (relatif au rayon seul : un petit arc dont la corde est sous la résolution reste un arc) ; note si la fin n'est pas sur le cercle |
| 102 courbe composite | 0 | segments joints (`join`), paramètre à partir de 0 (somme des intervalles des segments), erreur s'ils ne se touchent pas (tolérance `max(résolution, 1e-6 · max(1, |p|))`, `connection_eps`) ; un point 116 parmi les constituants est sauté (note) ; au plus 1 000 000 pôles joints (`max_composite_poles`), au-delà échec |
| 104 conique | 1 (ellipse) | ellipse en position standard (B = D = E = 0), complète si début = fin (même règle que 100) ; hyperbole, parabole et ellipse quelconque : non supportées |
| 106 données copieuses | 1-3 (points), 11, 12, 13 (polyligne ; 13 : vecteurs ignorés), 63 (polyligne fermée, sans point ajouté si déjà fermée) | points ou polyligne de degré 1 ; autres formes non supportées |
| 110 droite | 0 ; 1, 2 (note) | segment entre les deux points |
| 112 spline paramétrique | — | morceaux de Bézier cubiques (multiplicité 3 aux nœuds intérieurs), paramètre conservé ; raccord à la même tolérance que la 102 (`max(résolution, 1e-6 · max(1, |p|))` : coefficients écrits avec 7 chiffres), note au-delà de 1e-9 · max(1, |p|) (`connection_note_eps`), la fin du morceau précédent gardée ; au-delà de la tolérance : échec |
| 116 point | — | point |
| 118 surface réglée | 1 ; 0 entre deux 110 | rails normalisés sur [0, 1], unifiés (`unify_curves`), DIRFLG = 1 inverse le second ; degré 1 en v. Rails de poids différents (C1 = A1/w1, C2 = A2/w2) : interpoler les pôles homogènes donnerait le dénominateur (1 − v) w1 + v w2, de bonnes génératrices mais un v faux ; chaque rail est mis sur le dénominateur commun w1 w2 (A1 w2 et A2 w1, produit de Bernstein segment par segment, degré 2p le long des rails), la surface reste exacte. Un rail polynomial de poids constant ≠ 1 est d'abord ramené au poids 1 |
| 120 surface de révolution | — | `build_revolution` puis inversion u/v : **u sur la génératrice, v l'angle** (convention IGES, vérifiée sur l'écrivain libIGES) ; axe 110 obligatoire ; TA − SA jusqu'à 2π (1 + 1e-6), ramené à 2π (2π écrit avec 7 chiffres : `6.283186`) |
| 122 cylindre tabulé | — | directrice normalisée sur [0, 1], extrusion sur v ∈ [0, 1] |
| 124 matrice | 0 | chaînée (matrice de la matrice), appliquée aux pôles homogènes ; cycles détectés |
| 126 B-spline | toutes | pôles, nœuds, poids (PROP3 = 1 : poids ignorés) ; nœuds non serrés (périodiques) serrés ; restreinte à [V0, V1] ([V0, V1] vide, inversé ou hors des nœuds, p. ex. 0, 0 : tout le domaine des nœuds, note) ; degré ≤ 50 ; multiplicité d'un nœud ≤ p + 1 (au-delà : échec), un nœud de multiplicité p + 1 à l'intérieur du domaine (cassure : la courbe ou la surface est en deux morceaux, qui peuvent ne pas se toucher) conservé, y compris dans une 102 et entre les rails d'une 118 (l'élévation de degré et `unify_curves` de gbs le traitent depuis #297) ; domaine [k[p], k[n]] non vide |
| 128 surface B-spline | toutes | idem en u et en v, restreinte à [U0, U1] × [V0, V1] ; pôles u plus rapide |
| 142 courbe sur surface | — | lue via sa 144 : courbes 3D (CPTR) et 2D (BPTR) segment par segment ; l'échec de l'une est une note si l'autre est lue, une erreur en mode strict |
| 144 surface découpée | — | surface de base, contour extérieur (ou bornes naturelles si N1 = 0), trous |
| 406 propriété | 15 (nom) | nom attaché à l'entité qui la pointe ; des pointeurs additionnels illisibles laissent l'entité sans nom (note), sa géométrie est lue |

Ignorés (comptés) : 0, 123, 124 (lues via leurs utilisatrices), annotations 202-230, définitions 304, 310-322,
propriétés et associativités 402-414. Tout autre type (308 sous-figure, 186 et 5xx BREP, 143, 108, 190-198…) :
non supporté. Une entité non supportée sous plusieurs parents n'est rapportée qu'une fois (chaque parent est
en échec).

**Sélection** : les entités non physiquement dépendantes : subordinate 00, et 02 (logiquement dépendante
seulement, p. ex. membre d'un groupe 402), qui est une entité de premier rang ; `include_dependent` lit aussi
les physiquement dépendantes (01, 03) ; les entités d'espace paramétrique (use 05) ne sont lues que par leur
parent ; `include_blanked = false` saute les entités masquées.

**Fichiers hostiles** : profondeur d'imbrication bornée à 256 (124 de 124, 102 de 102, courbes de surfaces,
contours) : au-delà, l'entité est en échec (« nested deeper »), sans débordement de pile ; degré des B-splines
borné à 50 (le serrage des nœuds coûte p insertions par extrémité) ; une 102 jointe a au plus 1 000 000 de
pôles (une 102 qui liste deux fois la même 102 fermée, et ainsi de suite, double les pôles à chaque niveau :
2^40 pour un fichier de 10 Ko ; l'estimation avant chaque `join` compte l'élévation de degré) ; plages de
lignes P sans recouvrement (§ 1).

**Serrage des nœuds** (`nurbs_clamp.h`, partagé avec STEP) : si le nœud de début du domaine k[p] a déjà la
multiplicité p + 1 avec des nœuds avant lui, les j nœuds et les j premiers pôles sont retirés sans insertion
(auparavant un nœud était ajouté et un pôle mort gardé : multiplicité p + 2, `value` NaN à l'extrémité) ; de même
à la fin. Le lecteur STEP avait le même défaut (`tests_step_geometry.bspline_clamped_end_with_outside_knots`) ;
il refuse en outre des nœuds décroissants et un domaine [k[p], k[n]] vide.

**Unités** : la matrice 124 (translation) et les coordonnées des pôles sont multipliées par le facteur de
longueur ; les nœuds, poids, angles et les courbes d'espace paramétrique ne le sont pas.

## 3. Espace paramétrique des contours

Les courbes 2D des 142 sont données dans le paramétrage de la surface IGES. Il coïncide avec celui de la NURBS
lue pour les 128 (exact), mais pas pour une surface de révolution ou une surface construite sur un arc : la
NURBS rationnelle de l'arc ne suit l'angle qu'aux nœuds. `IgesTrimmedSurface::parameter_space_exact` le dit, et
une note est émise quand de telles courbes 2D existent. Les courbes 3D restent exactes.

## 4. API

```cpp
#include <gbs-io/iges/reader.h>
auto r = gbs::iges::read_iges_file("part.igs", {.target_unit_mm = 1., .strict = false});
if (!r) std::cerr << to_string(r.error());
for (const auto &c : r->curves) ... c.curve, c.source.label;
for (const auto &t : r->trimmed_surfaces) ... t.surface, t.outer->model_space, t.holes;
r->report.unsupported, r->report.failed, r->report.ignored, r->report.warnings;
```

Python (racine `pygbs.gbs`) : `read_iges(path, target_unit_mm=None, strict=False, include_blanked=True,
include_dependent=False)` et `read_iges_text(text, ...)` ; erreur fatale : `gbs.IgesReadError` (`RuntimeError`).
Le Global est exposé sous `report.global_section` (`global` est un mot réservé de Python).

## 5. Vérifications de conventions

- **Ordre des paramètres de la 124** : R11, R12, R13, T1, R21, R22, R23, T2, R31, R32, R33, T3 (ligne par ligne,
  translation en fin de ligne), conforme à libIGES (`entity124.cpp`) ; le plan initial supposait « R puis T ».
- **120** : u = génératrice, v = angle, d'après l'écrivain libIGES (`geom_cylinder.cpp`) et la relecture des
  fichiers écrits par `gbs-io/iges.h`.
- Vérifié sur le texte de la norme, lu dans le brouillon IGES 6.0 du 5 janvier 1998 (le texte de la 5.3 avec
  les ajouts de la 6.0, sans les marques de changement : une phrase peut différer de la 5.3) :
  - **124 chaînées** (§ 4.21 et § 3.2.3) : composées, la matrice pointée par le champ 7 d'une 124 s'applique
    après elle (R = R2 R1, T = R2 T1 + T2) ; c'est ce que fait `transform()`.
  - **Parent et enfant** (§ 3.2.3, figure 8(b)) : la matrice de l'enfant d'abord, puis celle du parent.
  - **118** (§ 4.17) : u le long des rails, v de la courbe 1 à la courbe 2, chaque rail ramené linéairement
    sur [0, 1] ; DIRFLG = 1 inverse la seule courbe 2 ; forme 0 : abscisse curviligne relative.
  - **122** (§ 4.19) : directrice ramenée sur [0, 1], génératrice (LX, LY, LZ) moins le début de la directrice,
    v ∈ [0, 1].
  - **102** (§ 4.4) : le paramètre part de T(0) = 0 et chaque constituant y occupe la longueur de son propre
    intervalle (T(i) = T(i − 1) + PE(i) − PS(i)). `join` gardait le début du premier constituant : la courbe
    jointe est maintenant ramenée à 0 (`composite_curve_parameter`).
  - **120** (§ 4.18) : S(x, θ), x le paramètre de la génératrice sur son propre intervalle, θ ∈ [SA, TA],
    rotation dans le sens direct autour de l'axe orienté comme la droite L, 0 < TA − SA ≤ 2π.
  - **126, 128** (annexe B) : les nœuds sont seulement dits croissants au sens large, sans borne de multiplicité ;
    T(0) ≤ V(0) < V(1) ≤ T(N).
- **Ce que la norme ne dit pas** :
  - La matrice d'une 142 ou d'une 144 : le tableau 4 ne cite que « surface découpée → surface », ni les
    contours d'une 144 ni les courbes d'une 142. Le lecteur applique la matrice de la 144 à la surface et aux
    courbes 3D de ses contours, et celle de la 142 à sa courbe 3D (CPTR), comme OCCT (`IGESToBRep_TopoSurface`,
    `IGESToBRep_TopoCurve`) ; les courbes d'espace paramétrique (BPTR) ne prennent que leurs propres matrices
    (§ 4.32 : une telle matrice reste dans l'espace paramétrique).
  - Un nœud intérieur de multiplicité p + 1 n'est ni permis ni interdit.
- **Écart connu** : d'après le § 3.2.3, la matrice du parent est sans effet sur un enfant seulement
  logiquement dépendant (subordinate 02, un enfant « instancié »). Le lecteur applique la matrice du parent à
  tous ses enfants, quel que soit ce drapeau.

## 6. Fichiers

| Fichier | Rôle |
|---|---|
| `gbs-io/iges/file.h` | sections, DE, jetons, accès aux entités |
| `gbs-io/iges/units.h` | drapeau et nom d'unité → millimètres |
| `gbs-io/iges/geometry.h` | `GeometryReader` : entités → NURBS, matrices, contours |
| `gbs-io/iges/reader.h` | `read_iges`, `read_iges_file`, options, rapport |
| `gbs-io/nurbs_clamp.h` | serrage des nœuds, partagé avec le lecteur STEP (déplacé de `step/geometry.h`) |
| `python/gbsBindIges.cpp` | liaisons Python |
| `tests/tests_iges_file.cpp`, `tests_iges_geometry.cpp`, `tests_iges_read.cpp`, `tests_iges_helpers.h` | tests C++ |
| `tests/in/iges/make_test_files.py` + `*.igs` | fichiers de test générés |
| `gbs-occt/tests/tests_iges_read_occt.cpp` | comparaison avec OCCT |
| `python/tests/test_iges.py` | tests Python |

## 7. Bilan des tests (décembre 2026)

| Cible | Résultat |
|---|---|
| `tests_iges_file` | 20 cas, 201 assertions, tous verts (dont plages P qui se recouvrent) |
| `tests_iges_geometry` | 41 cas, 1325 assertions, tous verts (avec les cassures : 126 en deux morceaux, dans une 102, rail d'une 118, génératrice d'une 120, directrice d'une 122, restreinte à [V0, V1], 128 ; nœuds à `knot_eps` près ; paramètre d'une 102 ; dont les corrections des relectures : dépendance logique, angles de 120, petits arcs, imbrication profonde, noms illisibles, constituants 116, contours stricts, 112 non jointive, degré borné, 106 formes 13 et 63, 128 serrée en v, ordre des matrices parent/enfant ; puis serrage d'une extrémité déjà de multiplicité p + 1, multiplicités bornées, 102 de taille bornée, 118 entre rails de poids différents, 112 écrite avec 7 chiffres, [V0, V1] vide ou hors des nœuds) |
| `tests_step_geometry` (cible STEP, fichier partagé `nurbs_clamp.h`) | 23 cas, 9105 assertions, tous verts (dont `bspline_clamped_end_with_outside_knots` et `bspline_with_a_break_in_a_composite`, le cas de #297 dans une `COMPOSITE_CURVE`) |
| `tests_iges_read` | 12 cas, 616 assertions, tous verts (dont relecture de l'écrivain libIGES et de `add_brep`) |
| `python/tests/test_iges.py` | 6 tests verts |
| `gbs-occt_tests -tc="tests_iges_read_occt*"` (OCCT 8, `build-occt8`) | 3 cas, 684 assertions, tous verts ; voir § 7.1 |

Les fichiers écrits par libIGES ont environ 13 chiffres significatifs (`FormatPDREal` : chiffres de la
résolution + 4) : les relectures sont comparées à 1e-9.

### 7.1 Comparaison avec OCCT

Les courbes, surfaces et contours lus par gbs dans chaque fichier de `tests/in/iges` (et dans un fichier écrit
par gbs : cylindre rationnel, surface de révolution) sont sur les formes lues par `IGESControl_Reader`, et le
nombre de faces est le même. Seuls les ensembles de points sont comparés, pas les paramétrages ; les courbes
sont projetées sur chaque arête d'OCCT et les surfaces sur la surface (non découpée) de chaque face
(`BRepExtrema_DistShapeShape` sur le compound entier donnait 1,8 pour un point en bout d'arête).

La comparaison se fait dans les deux sens : les points des arêtes d'OCCT sont aussi projetés sur la géométrie
de gbs (une arête libre sur une courbe de gbs ; une arête de face sur un contour de gbs, ou sur une surface de
gbs sans contour), de sorte qu'une courbe ou un contour tronqué par gbs serait détecté.

**Écart attribué à OCCT** (`tests_iges_read_occt.chained_matrices`) : dans `transform.igs`, la matrice A d'un
cercle pointe elle-même vers une matrice B (champ 7 de son DE). gbs compose (B après A) ; OCCT 8 n'applique
que A (cercle à z = 0 au lieu de z = 5). La composition est aussi le contrat d'OCCT :
`IGESData_TransfEntity.hxx`, lignes 34-37 : « if a TransfEntity has in its Directory Part, a Transf, this means
that it is Compound, Value must return the global result » ; or `Value()` de A ne rend que A (sonde de la
relecture). La norme confirme la lecture de gbs (§ 3.2.3 : « the points represented by entity XXX are first
operated on by matrix 1. The transformed points resulting from application of matrix 1 are then operated on
by matrix 2 » ; voir § 5). Le test fige l'écart (la géométrie de gbs, décalée
de B, est sur celle d'OCCT) plutôt que de le masquer.

## 8. Suite

- Import BREP : faces d'un `brep::Model` depuis les 144 (couture des contours), puis 186/5xx.
- 104 hyperbole et parabole (NURBS rationnelles exactes), ellipse quelconque, 118 forme 0 générale, 108, 143,
  308/408 (sous-figures).
