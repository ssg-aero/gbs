# Palier 8 — PR 7b : congé tritangent sur des ensembles de faces en boucle

| | |
|---|---|
| PR | branche `feat/brep-full-round-chain-loops` (sur master 3fde350) |
| Document de référence | [brep_palier8_face_blends.md](brep_palier8_face_blends.md), § 3, § 7 (ligne 7b) ; PR 7 : [brep8_pr07_full_round_face_sets.md](brep8_pr07_full_round_face_sets.md) ; cadrage validé le 1ᵉʳ déc. 2026 (scénario et dix décisions, § 9) |
| Fichiers | `gbs-brep/full_round.h` (`Chain::loop`, `Chain::swapped`, `chain_setup`, `check_sets`, `setup`, `end_faces`, `piece_setup`, `reduce`, `merge_primitives`, `chain_round` ; `full_round_geometry` à listes et `full_round_sets`, publiques ; `round_a_loop` et `refuse_loop` retirées), `gbs-brep/fillet.h` (`crease_curve`), `gbs-brep/unify.h` (`merge_faces`), `tests/tests_brep_full_round_chain_loops.cpp` (nouveau), `tests/tests_brep_full_round_sets.cpp` (deux attentes de refus devenues des constructions ou des refus ordinaires), `tests/tests_brep_full_round.cpp` (une attente du bout en D, § 12), `python/gbsBindBrepOps.cpp`, `python/tests/test_brep_ops.py`, `docs/sources/brep/reference/python_themes.py` et `python.md` (le nom ajouté), `docs/sources/examples/gbs_examples.py` (galerie), `docs/sources/design/brep_palier8_face_blends.md` (statut, plan, bilan), `docs/sources/brep/limits.md`, `News.md`, cette note |
| Statut | Implémentée ; relecture de 7211d8a et rapport d'usage traités (§ 11) ; seconde relecture (c6a2281) traitée (§ 12) ; points validés le 2 déc. 2026 (§ 14) |

## 1. Objectif

`fillet_full_round` sur des ensembles de faces dont le guide **fait le tour d'une boucle** : le
dessus d'une paroi au chant en stade (flancs en plans et demi-cylindres, dessus en anneau), le chant
d'une plaque à coins arrondis (huit faces au milieu), le bord d'un disque en deux demi-cylindres, le
bout d'un tube dont un flanc est fermé par sa couture et l'autre en plusieurs faces. Jusqu'ici, toute
boucle avec un ensemble de plus d'une face était refusée d'entrée, avec le conseil de congéer les
arêtes du dessus (qui laisse un méplat).

S'y ajoutent, dans le périmètre de la décision 1 :
- `full_round_geometry` sur des ensembles (une `EdgeBlend` par morceau) ;
- `full_round_sets`, qui complète les ensembles comme le dit le refus `PartialChain` ;
- le message du bout en plusieurs faces qui n'est pas un bout arrondi (défaut E1 du cadrage).

L'API ne change pas pour `fillet_full_round` : les appels qui étaient refusés construisent.

## 2. Démarche

### 2.1 La boucle en chaîne

Le guide (les arêtes de M avec F1) est une chaîne **sans bout** quand chacun de ses sommets porte
deux de ses arêtes, comme les arêtes de M avec F2 (`chain_setup`, `Chain::loop`). La chaîne part du
premier sommet de sa première arête, le long de celle-ci (décision 2). Tous les sommets du guide
sont des jonctions : il n'y a ni face de bout, ni recherche des bouts de M (`c.vertex`, `c.end`
restent vides), et `piece_setup` ne marque aucun bout de chaîne. La vérification de coude porte
aussi sur la jonction de la dernière arête avec la première.

Les faces de M peuvent avoir plusieurs contours en boucle : l'anneau du dessus d'une paroi, un
contour sur le guide, l'autre sur les arêtes avec F2. Une arête de M qui n'est ni avec un côté ni
entre deux faces de M reste refusée (« a middle meeting a face other than the sides »).

`pieces_of` ne change pas : une pièce par arête, coupée où un contact change de face. Le
classement par arête puis le long de l'arête donne l'ordre de la chaîne ; la jonction du dernier
morceau au premier est une jonction ordinaire.

### 2.2 La copie réduite

`reduce` fait ce qu'il faisait pour une chaîne ouverte, avec trois différences :
- une arête entre deux faces d'un côté est aussi rattachée à la jonction du dernier morceau et du
  premier ;
- un contour d'une face d'un côté qui est **tout entier** le long de M (le dessus et le dessous de
  la plaque dont le chant est le milieu) est remplacé par tous ses morceaux ;
- les morceaux d'une face qui enjambent le départ de la chaîne (indices {0, …, n − 1}) sont pris à
  partir du premier après le trou de leur suite ;
- aucune réduction aux bouts.

### 2.3 Un côté fermé par sa couture

Le cas du bout de tube (un flanc fermé par sa couture, l'autre en faces) : le guide est l'arête
fermée du flanc fermé, et son sommet est sur la couture. La chaîne part de ce sommet, l'arête est
coupée là où les morceaux se rencontrent (`split_edge` coupe une arête fermée), et la couture
reste où elle est : c'est la décision 3, la couture est une cassure du chemin des ensembles, sans
`SeamMove`. Quand le flanc fermé est donné en second, les côtés sont **permutés** (`Chain::swapped`) :
le flanc fermé devient le premier, et la couture est le départ (§ 3). Deux côtés fermés le long du
milieu avec des ensembles sont refusés (le conseil : une face chacun, sinon le congé des arêtes) ; ce
refus est atteint par un flanc de révolution en deux bandes (une face fermée par sa couture le long
du milieu, une autre en dessous), et le conseil suivi construit (§ 11). Le flanc fermé doit être une
primitive (un cylindre) : sur une B-spline fermée non périodique (le prisme d'une ellipse), le contact
d'un morceau est lu au-delà de ses bouts, donc à travers la couture, où la surface n'a pas de
paramètres ; c'est refusé dès la mise en place, avec le conseil du congé des arêtes (une face de
chaque côté, chacune le long d'une arête fermée, construit par la PR 5).

### 2.4 Congé, fusion et contrôles

`blend` reçoit la chaîne fermée des arêtes des morceaux, comme le contournement par le congé
d'arêtes. `merge_primitives` fond aussi le dernier congé avec le premier quand ils sont sur une même
primitive (décision 4) : le bord d'un disque en deux moitiés donne **un seul tore**, le même solide
que le bord d'une face (PR 4) ; les quarts de tore d'une paroi aux arcs en quarts sont fondus.
`kept_within`, `drop_lunes` et l'écart de 3 `tol` (+ `approx_tol`) s'appliquent sans changement,
jonction de fermeture comprise (décision 10).

### 2.5 Le pli d'une peau lue hors de ses bornes (`crease_curve`)

La paroi en stade au chant décalé de 0,05 (arcs extérieurs non concentriques) levait une exception
interne : « Surface U eval 1.0124 out of bounds ». `crease_curve` (`fillet.h`, palier 4), qui cherche
la courbe où deux congés d'une chaîne se rencontrent, lisait une peau B-spline hors de ses bornes
(un itéré de Gauss-Newton, ou les courbes interpolées entre les points). Une lecture hors bornes
compte désormais comme un point non trouvé : pas de pli ; seule l'erreur de lecture hors bornes
(`OutOfBoundsEval`) est prise, toute autre erreur de domaine (de l'interpolation du pli) sort comme
avant (§ 11). La jonction est alors refusée par le
message existant (« lower tol under 1e-08 … »), et le conseil, suivi, construit (§ 6). Ce n'est pas
un nouveau traitement des cassures proches : le refus et son conseil sont ceux de la PR 7.

### 2.6 `full_round_geometry` à listes, `full_round_sets`

- `full_round_geometry(m, s, span faces1, span middle, span faces2, o)` et sa jumelle sur
  `std::vector` rendent `BuildResult<std::vector<EdgeBlend<T>>>` : `chain_setup`, `pieces_of`,
  `piece_setup` et `geometry` sur chaque morceau, sans copie ni réduction ; pour chacune, `edge`
  est l'arête du guide du solide donné, `t1`, `t2` sa plage. Avec une face par liste, la
  `EdgeBlend` unique de la surcharge à une face. Un ensemble incomplet : `PartialChain`, les faces
  à ajouter nommées (`setup` reçoit `one_each = false`). En Python, la même fonction rend une liste
  quand on lui passe des listes.
- `full_round_sets(m, s, faces1, middle, faces2, o)` : `missing_faces` répété jusqu'à ce que rien
  ne s'ajoute, les faces données d'abord ; la propagation de chaque côté s'arrête à un bout arrondi
  d'une face (`rounded_end_across`, § 12 C1). En Python, un tuple de trois listes (le GIL rendu pour la
  recherche seulement).

### 2.7 Le bout en plusieurs faces (E1)

Un bout de M en plusieurs faces qui n'est pas un bout arrondi (un bout plat coupé en faces
coplanaires, une proue, un bout lisse en deux surfaces) nommait seulement M, sans conseil, comme
une proue. Le refus nomme maintenant les faces du bout et conseille `unify_faces` sur les faces du
solide quand celui-ci les fond (essayé sur une copie du modèle, après un point d'arrêt), le congé
des arêtes sinon. Le texte « several faces at an end » est gardé.

## 3. Écarts au cadrage

- **Couture d'un côté fermé donné en second.** Le cadrage attendait « même résultat les côtés
  permutés » pour le bout de tube, par une couture coupée en cassure. Le code trouvé est plus simple :
  le côté fermé est pris en premier (`Chain::swapped`), sa couture est le départ. Les quatre ordres
  du tube construisent le même solide (§ 6). Conséquence visible : `full_round_geometry` à listes
  rend alors des `EdgeBlend` dont `edge` est une arête de M avec `faces2` (documenté). Point 1 du
  § 14.
- **Le refus de la décision 9a** (une couture que le contact longe au lieu de la franchir) n'est
  pas écrit : avec le côté fermé pris en premier, sa couture est un sommet du guide, et aucune pièce
  n'atteint ce cas. **Le refus de la décision 9c** (un guide en 8) est celui qui existait : un
  sommet à plus de deux arêtes du guide, « the edges of the middle with the first side branch »,
  avec le conseil du congé des arêtes ; il n'est pas exercé par un test (pas de pièce).
- **Le refus « boucle » d'un ensemble incomplet** est devenu le refus ordinaire `PartialChain`
  (E2 disparu) : deux attentes de `tests_brep_full_round_sets` changent (`refusals`,
  `loop_said_at_once` renommé `loop_given_in_part`). Une seule face par côté passe toujours par le
  chemin à une face, dont le refus était déjà `PartialChain` pour ces pièces : la paroi en stade
  1/1/1 donne les six faces à ajouter.
- **`crease_curve` touché** (palier 4) : hors du périmètre annoncé, mais c'est la cause d'un refus
  par message interne sur une pièce du scénario (§ 2.5). Point 2 du § 14.
- **OCCT** : la comparaison prévue au plan (paroi abaissée aux centres fusionnée avec le tube balayé)
  n'est pas faite dans cette passe.

## 4. Refus

Le modèle est inchangé après chaque refus. Chaque conseil est suivi dans un test :

| Refus | Code | Conseil suivi |
|---|---|---|
| ensemble incomplet en boucle (paroi en stade, un plan par côté) | `NonGeneric`, `PartialChain` | les six faces nommées ajoutées : construit (13 faces) |
| jonction de deux congés qui ne se rencontrent pas à `tol` (stade au chant décalé de 0,05 et 0,1, `tol` 10⁻⁷) | `NonGeneric` | `tol` abaissé comme dit (10⁻⁸) : construit, G1, 17 faces |
| un bout plat coupé en deux faces coplanaires (E1) | `NonGeneric` | `unify_faces` sur les faces du solide : construit, volume de la forme fermée à 10⁻⁸ |
| une proue (deux plans en V au bout) | `NonGeneric` | congé des arêtes du dessus à 0,49 de la demi-largeur : construit |
| deux côtés fermés le long du milieu avec des ensembles | `NonGeneric` | atteint par un flanc de révolution en deux bandes ; une face de chaque côté : construit |
| un côté fermé sur une B-spline fermée (prisme d'une ellipse), l'autre en faces | `NonGeneric` | congé des arêtes : construit (seul conseil donné : `unify_faces` ne mène pas à une face de chaque côté, § 13) |
| ensembles arrêtés avant un bout arrondi d'une face | `NonGeneric`, `PartialChain` (§ 13) | les faces nommées ajoutées, ou `full_round_sets` : construit |
| faces au bout qui ne sont pas un bout arrondi : bout arrondi en plusieurs faces avec les côtés donnés en partie, ou bout dont un morceau est sur un côté (bout en D) | `NonGeneric` | fondre les faces du bout (`unify_faces`), puis compléter les ensembles (`full_round_sets`) : construit (mur en L au bout en deux arcs) ; bout en D : refus « tangent to one side only », congé des arêtes |
| faces au bout sur des surfaces différentes, que la fusion ne réunit pas (bout plat aux arêtes arrondies) | `NonGeneric` | congé des arêtes du milieu sous la demi-largeur et sous les rayons des faces du bout : construit |
| une face de `faces1` et une de `faces2` sur un même flanc | `InvalidId` (aussi par `full_round_sets`) | — (erreur de saisie) |
| ce que le congé a fait ne passe pas `check` (filet de sécurité) | `NonGeneric`, faces du solide donné nommées | congé des arêtes : construit (anneau aux cassures à 10⁻⁵ rad, défaut d'avant le correctif) |
| une face donnée ne passe déjà pas `check` (dit en tête de tout refus) | `NonGeneric`, la face nommée | — (réparer l'entrée) |
| arêtes de M avec un côté en boucle, avec l'autre non | `NonGeneric` | non atteint par une pièce |

## 5. Ce qui change pour un appelant

- `fillet_full_round` : des ensembles en boucle construisent ; un ensemble incomplet qui ferait une
  boucle reçoit le refus `PartialChain` ordinaire ; le bout en plusieurs faces nomme ses faces et
  dit quoi faire.
- Nouveau, non cassant : `full_round_geometry` à listes (C++ `span` et `vector`, Python par le type
  des arguments), `full_round_sets` (C++, Python).
- Une jonction de congés de palier 4 qui levait l'exception « Surface … out of bounds » est un refus
  propre (§ 2.5).
- La surcharge à une face de chaque ne change pas ; son conseil « give the sets of faces to
  fillet_full_round » dit aussi « or as lists to full_round_geometry ».

## 6. Tests

`tests/tests_brep_full_round_chain_loops.cpp` (nouveau, 12 cas). Partout où le tableau dit
« maillage fermé », le solide est aussi écrit en STEP et relu : un solide, autant de faces, `check`
vrai, volume à 10⁻⁶ en relatif ; le balayage le fait sur ses 30 solides.

| Test | Attendu | Mesuré |
|---|---|---|
| paroi en stade 4/1/4, les deux ordres (`stadium_wall`) | 13 faces, deux cylindres et deux demi-tores, quatre jonctions G1 sous `angular_tol` ; volume ôté r² (2 − π/2)(2L + 2π(ρ + w/2)) = 0,0841362604 à 10⁻⁹ (tol 10⁻⁷, solide donné en forme fermée) ; maillage fermé | 6,6·10⁻¹¹ et 1,0·10⁻¹⁰ |
| arcs en quarts 6/1/6, dessus coupé en deux 4/2/4 (`stadium_variants`) | quatre congés (quarts de tore fondus ; cylindres fondus à travers la coupe), même volume à 10⁻⁹, maillage fermé | 17 et 13 faces, 3,2·10⁻¹¹ et 6,6·10⁻¹¹ |
| chant d'une plaque 1/8/1 (`plate_rim`) | 10 faces : quatre cylindres, quatre quarts de tore, huit jonctions G1 ; A (2(a − 2Rc) + 2(b − 2Rc) + 2π(Rc − d)) = 0,0472177538 à 10⁻⁹ | 1,2·10⁻¹¹ |
| bord d'un disque en deux moitiés 1/2/1 (`disc_rim_in_two_halves`) | le même solide que le bord d'une face (PR 4) : volume à 10⁻⁹ de celui-ci, Pappus à 10⁻⁸ | 3 faces, **un** tore ; 1,1·10⁻¹¹ |
| ensemble incomplet (`given_in_part`) : une face par côté, puis en listes | `PartialChain`, six faces nommées, sans « round a loop » ; ajoutées : 13 faces | vérifié |
| bout de tube (`tube_end`) : intérieur fermé et extérieur en deux, dans les deux ordres ; intérieur en deux et extérieur fermé (couture à 45°), dans les deux ordres ; intérieur en deux, extérieur en trois | un tore, A·2π(Ri + r) = 0,0455079298 à 10⁻⁸, maillage fermé | 5 faces (7 pour 2/1/3), écart sous 10⁻¹² |
| stade au chant décalé de 0,05 et 0,1 (`stadium_off_centre`) | refus « lower tol », suivi : G1 sous `angular_tol`, sommets à 3 `tol` ; volume entre celui du stade concentrique et celui d'un stade plus large de δ | 17 faces ; angle 3,6·10⁻⁷ ; 0,0954 et 0,1080 (concentrique 0,0841) |
| balayage du stade au chant décalé (`stadium_breaks_near_one_another`) : δ ∈ {0,1 ; 1 ; 10 ; 100 ; 1000} `tol` × `tol` ∈ {10⁻⁶ ; 10⁻⁵} relatifs × échelles {10⁻³ ; 1 ; 10³} (30 cas) | construit dans les tolérances, ou refus dont le conseil, suivi une fois, construit ; aucune face plus étroite que `tol` ; volume encadré | **15 construits d'emblée, 15 après `tol` abaissé**, aucune lune ; angle au plus 2·10⁻⁶ ; écart des sommets au plus 1,2 `tol` ; maillés fermés et relus de STEP (voir la remarque ci-dessous) |
| `full_round_geometry` à listes (`geometry_of_sets`) | stade : 4 `EdgeBlend` exactes (2 cylindres, 2 tores), chacune sur son arête du guide et sa plage, voisines jointes en boucle, modèle inchangé ; incomplet : `PartialChain` ; une face par liste : la `EdgeBlend` de la surcharge à une face | vérifié |
| `full_round_sets` (`sets_completed`) | depuis un plan de chaque flanc : 4/1/4, face donnée en tête, construit ; idempotent ; face morte : `InvalidId` ; modèle inchangé | vérifié |
| bout en plusieurs faces, E1 (`end_in_several_faces`) | bout plat coupé : faces nommées, `unify_faces`, construit ; proue : congé des arêtes, construit | vérifié |
| arrêt (`stopped`) | paroi en stade : 10 points d'arrêt ; arrêt au premier, au milieu, au dernier : `Cancelled`, modèle intact | vérifié |

Python (`test_fillet_full_round_chain_loops`) : le scénario du § 2.1 du cadrage (13 faces, deux
tores, le volume à 10⁻⁸), `full_round_geometry` à listes (quatre morceaux), `full_round_sets` depuis
une face de chaque flanc, le refus `partial_chain` et ses six faces, les docstrings.

Galerie : `full_round_stadium_wall` (via `test_examples.test_fillets` : valide, maillage fermé,
volume à 10⁻⁶ en relatif). Rendu réel : 13 faces, V = 2,526, valide, fermé.

**Remarque STEP (hors de cette PR).** À l'échelle 10⁻³, l'écrivain STEP aux options par défaut
retire des peaux les intervalles de nœuds plus courts que `knot_tol` = 10⁻⁶ (absolu) : le solide relu
perd une tranche aussi épaisse que l'écart des cassures (2,8·10⁻¹³ sur 2,5·10⁻⁹ à δ = 10⁻⁶, soit
10⁻⁴ en relatif), alors que le solide donné se relit exactement. Avec `approx_tol` et `knot_tol`
à l'échelle de la pièce (10⁻⁵ k et 10⁻⁶ k), les 30 solides se relisent au volume. Le test passe
ces options ; le défaut de l'écrivain n'est pas traité ici.

Aux options par défaut (`tol` 10⁻⁶), le stade au chant décalé de 0,05 et de 0,1 construit d'emblée
(17 faces, `check` vrai) ; le refus du tableau est celui de `tol` 10⁻⁷.

**Comptes après la vérification finale** (§ 12.1 ; build Release, env `dev-3.13`, OCCT activé) :
- `tests_brep_full_round_chain_loops` : 22 cas, 1413 assertions ; `tests_brep_full_round_sets` : 42
  cas, 2960 assertions ; `tests_brep_full_round` : 71 cas, 11 052 assertions (+2 cas :
  `rounded_end_drafted_sides_in_part`, `flat_end_with_rounded_edges`) ;
- ctest `-j8` : **1180/1180** ; pytest (même module, vérifié par `cmp`) : **243 passés** ;
- `docs/sources/brep/examples/full_round_sets.py` (`verify`) : « checked ».

**Comptes après la seconde relecture** (§ 12 ; build Release, env `dev-3.13`, OCCT activé) :
- `tests_brep_full_round_chain_loops` : 22 cas, 1413 assertions ; `tests_brep_full_round_sets` : 42
  cas, 2960 assertions ; `tests_brep_full_round` : 69 cas, 10 962 assertions ;
- ctest `-j8` : **1178/1178** ; pytest (`python -s -m pytest python/tests`, le module du build
  copié hors du dépôt, son chemin vérifié par `pygbs.gbs.__file__`) : **243 passés** ;
- `docs/sources/brep/examples/full_round_sets.py` (`verify`) : « checked ».

**Comptes après la relecture** (§ 11 ; build Release, env `dev-3.13`, OCCT activé) :
- `tests_brep_full_round_chain_loops` : 20 cas, 1349 assertions ; `tests_brep_full_round_sets` : 41
  cas ; `tests_brep_full_round` : 69 cas ;
- ctest `-j8` : **1175/1175** ; pytest : **243 passés** ;
- balayage du stade au chant décalé (30 cas) : inchangé, 15 construits d'emblée, 15 après `tol`
  abaissé ; aucun refus nouveau.

**Comptes** (build Release, env `dev-3.13`, OCCT activé, au commit 7211d8a) :
- ctest `-j8` : **1164/1164**, dont les 4 tests « fast math », les tests `doc_` et `gbs-occt_tests` ;
- `tests_brep_full_round_chain_loops` : 12 cas, 1225 assertions ; `tests_brep_full_round_sets` : 39
  cas ; `tests_brep_full_round` : 69 cas, inchangés ;
- pytest (`python -s -m pytest` sur `python/tests`, le module copié hors du dépôt) : **243 passés**.

Aucun avertissement de compilation nouveau (seul reste celui de `strip` sur le module Python).
`full_round_sets` est ajoutée à `docs/sources/brep/reference/python_themes.py` et la page
`python.md` régénérée (`make_python_reference.py`), comme l'exige `test_python_reference_is_current`.

## 7. Invariants

Garantis par les tests :
- résultat `check` sans défaut, maillage fermé sur toutes les pièces en boucle ; et, par
  construction, aucun résultat de `fillet_full_round` dont les faces faites ou leurs voisines ont un
  défaut que `check` voit (`made_faults`, § 11) ;
- congés G1 sous `angular_tol` à leurs jonctions, jonction de fermeture comprise ;
- modèle inchangé après un refus ou un arrêt ;
- `full_round_geometry` et `full_round_sets` ne modifient pas le modèle ;
- devant un bout arrondi d'une face, les ensembles rendus par `full_round_sets` construisent tels
  quels (mur en L, nervure droite aux trois échelles).

Non garantis :
- un bout arrondi en plusieurs faces n'est pas reconnu par `full_round_sets` (ensembles rendus tels
  quels, refus ensuite) ;
- le contrôle `made_faults` est face par face : un défaut de coque (orientation, coque ouverte) n'y
  est pas cherché ;
- une face donnée déjà fautive n'est signalée que si le congé refuse (`given_faults`) : quand il
  construit, elle n'est pas contrôlée ;
- la couture d'un côté fermé qui n'est pas le premier est déplacée au départ de la boucle par la
  permutation des côtés ; avec deux côtés fermés et des ensembles, refusé ;
- le volume des pièces sans forme fermée (stade au chant décalé) n'est qu'encadré ;
- le nombre de tores fondus autour d'une boucle quand des cassures des deux ensembles sont proches
  (quelques `tol` à quelques centaines de `tol`) : il varie avec `tol`, sans monotonie (§ 11, E) ;
  le solide reste valide et son volume celui de la forme fermée.

## 8. Estimation

| Partie | Prévu (h) | Passé (h, environ) |
|---|---|---|
| `chain_setup` en boucle, `reduce`, fusion à travers le départ | 5,5 | 0,5 |
| coupe à la couture, arête fermée du guide | 2 | 0,3 (la permutation des côtés) |
| `full_round_geometry` à listes, `full_round_sets`, E1 | 2,5 | 0,3 |
| tests C++, balayage, `crease_curve` | 3 | 0,7 |
| Python, galerie, note, News, `limits.md` | 1,5 | 0,7 |
| **Total** | **13 à 15** | **≈ 2,5** |

L'écart vient de ce que la PR 7 avait déjà tout ce qu'il fallait : `blend` sur une chaîne fermée,
la marche des morceaux et la réduction ; les quatre endroits du cadrage (§ 3.1) ont suffi.

## 9. Décisions du cadrage (validées le 1ᵉʳ déc. 2026)

1. **Périmètre** : boucles en chaîne, `full_round_geometry` à listes, `full_round_sets`, E1 ; la
   face de bout en plusieurs faces construite en PR 7c. **Fait** (le bout de tube compris).
2. **Départ au premier sommet du guide.** **Fait** ; pour un guide d'une arête fermée, son sommet,
   sur la couture du côté fermé.
3. **Pas de `SeamMove` avec des ensembles.** **Fait**, autrement que prévu : la couture d'un côté
   fermé est le départ de la boucle (le côté fermé pris en premier), pas une cassure coupée en cours
   de morceau (§ 3).
4. **Congés d'une même primitive fondus autour de la boucle**, le dernier avec le premier.
   **Fait** : le disque en deux moitiés et le bout de tube donnent un seul tore.
5. **`full_round_geometry` à listes par surcharge.** **Fait** (C++ et Python).
6. **`full_round_sets` publique.** **Fait** (C++ et Python).
7. **E1 corrigé**, chaque conseil vérifié. **Fait** (§ 2.7).
8. **Refus de la PR 7 gardés tels quels, valables dans une boucle.** **Fait** : aucun n'a changé ;
   ceux qui interviennent dans une boucle (jonction hors tolérances) sont exercés par le balayage.
9. **Nouveaux refus propres à la boucle.** **En partie** : l'arête du milieu en boucle avec un côté
   et pas avec l'autre, et les deux côtés fermés, sont écrits ; le guide en 8 garde le refus de
   bifurcation existant ; la couture longée n'est pas écrite, aucun cas ne l'atteint (§ 3).
10. **Garde-fou de dérive** : aucune nouvelle tolérance ni nouveau traitement des cassures proches.
    **Fait** ; le correctif de `crease_curve` change une exception interne en « pas de pli », ce
    qui ramène au refus existant (§ 2.5).

## 10. Points validés

Repris et validés, avec ceux des relectures, au § 14 (points 1 et 2).

## 11. Relecture de 7211d8a et rapport d'usage

Chaque constat a son test ; « échoue avant » : vérifié en annulant le correctif (A), ou par
construction (le message, la raison ou le code attendus n'existaient pas avant ; sorties de la
relecture et du rapport d'usage à l'appui).

| # | Constat | Cause | Correctif | Test |
|---|---|---|---|---|
| A | Anneau 3/1/3, cassures décalées de 10⁻⁵ rad, `tol` 2,97·10⁻⁸ (conseil suivi) : construit, `check` faux (`same_parameter_violated`, 4·10⁻⁶ ≈ 130 `tol`, arêtes 85, 93, 94) | `merge_faces` (`unify.h`, master) : en fondant le tore du morceau 3 dans celui des morceaux 0 à 2, la face fondue dépassait de 5·10⁻⁶ rad la fenêtre du paramètre périodique ; sous 1·10⁻⁶ de la période (6,3·10⁻⁶ rad), la fenêtre était gardée, la pcourbe lue tronquée par `value_onto_bounds`. **Défaut de master** : il existe sur une chaîne ouverte de la PR 7 (arc de paroi de −1 à 5,5 rad, 3 cassures décalées de 10⁻⁵ rad, `tol` 5·10⁻⁸ : 14 faces, `check` faux) ; la fusion de fermeture n'y est pour rien | la fenêtre est déplacée pour tout dépassement quand la face tient dans une période ; et `made_faults` : les contrôles de `check` (ses tolérances) sur les faces faites et leurs voisines, refus « fails check … fillet the edges » sinon (coût : `check` du résultat entier = 5,9 % du congé sur le mur en L, 4,6 % sur le stade ; `made_faults` en fait moins) | `fillets_merged_within_their_window` (anneau à 10⁻⁵ et 1,5·10⁻⁵ rad, arc ouvert ; sans le correctif : refus par le filet, le test échoue) ; `made_faults_seen` (pcourbe faussée vue) |
| B | Bout de tube au flanc fermé B-spline (prisme d'ellipse), autre flanc en 3 faces : 8/8 refusés « the loop not starting there » (faux), sans conseil | le contact d'un morceau est lu au-delà de ses bouts (−0,27 à 0,57 en u pour un morceau de 0 à 0,33) ; sur une B-spline non périodique la couture n'a rien au-delà ; le rogner aux bornes du morceau ne suffit pas (le contact est lu ensuite hors de la courbe rognée) : hors des 45 minutes | refus dès `chain_setup`, message juste, conseil du congé des arêtes ; la note (§ 1, § 2.3) et `limits.md` disent « sur un cylindre » | `tube_end_on_a_closed_bspline` : refusé dans les deux ordres, modèle inchangé, congé des arêtes construit ; une face de chaque côté construit |
| C1 | `full_round_sets` devant un bout arrondi : 1/1/1, puis refus « rounded end of several faces: unify_faces » (impossible) | `missing_faces` : la propagation tangente d'un flanc traverse le bout arrondi jusqu'à l'autre flanc ; aucune face n'est alors ajoutée. Corriger la complétion demande de reconnaître le bout arrondi avant les flancs : non fait à cette passe (fait depuis, § 12 C1) | le refus dit la vraie cause : `unify_faces` essayé sur une copie ; s'il ne fond pas les faces du bout en une, « not one rounded end … give every face of each side up to the end » | `rounded_end_given_in_part` ; exemple de la doc (`verify`) |
| C2 | `full_round_sets` ne contrôle pas ses entrées (fond donné en flanc, même face dans deux ensembles, deux faces d'un flanc) ; `fillet_full_round` répond ensuite « middle face with holes: split it » | rien n'était contrôlé avant la complétion | **choix : refus dans `full_round_sets`**, `InvalidId`, message propre à chaque cas ; et `fillet_full_round` refuse deux faces d'un flanc de même (`check_sets`, après le refus du bout arrondi donné dans un ensemble) | `sets_checked_before_completed` (4 cas + `fillet_full_round`), Python, exemple |
| D1 | Distance « breaks … apart » fausse en boucle (1,04 pour 6·10⁻⁶) | la mesure était le plus court morceau ; des cassures à moins de quelques `tol` d'une jonction ne font pas de morceau | la cassure de l'autre côté la plus proche de chaque jonction, son écart le long du guide, compté entre `tol` et 200 `tol` | `breaks_apart_in_the_message` (9·10⁻⁶ et 6·10⁻⁶ selon l'ordre ; conseil suivi : construit) |
| D2 | `full_round_geometry` à une face : raison `unspecified`, `partial_chain` en listes | le refus à une face passait par `without_reason` | même raison, `PartialChain` (le type ne change pas ; aucun test existant ne vérifiait `unspecified`) | `geometry_of_one_face_each`, Python |
| D3 | Refus « deux côtés fermés avec des ensembles » annoncé, jamais atteint | — | atteint : flanc de révolution en deux bandes ; docstring précisée | `both_sides_closed_with_sets` |
| D4 | « then give the faces merged » ne dit pas que les identifiants changent | — | « (new faces: find them on the solid) » | messages vérifiés par les tests de refus existants |
| E | Nombre de tores fondus variable avec `tol` | les congés diffèrent réellement (les cassures à moins de `tol` sont une seule place, au-delà un morceau à part) et `merge_faces` refuse certaines fusions de morceaux de 10⁻⁵ rad (relevé : la fusion 32 + 28 refusée ; cause exacte non isolée, ses comparaisons de paramètres sont à 100 × 10⁻⁶ de la période) : pas de nouvelle tolérance (décision 10) | dit dans la note (§ 7) et `limits.md` | volume de la forme fermée vérifié quel que soit le nombre de tores (`fillets_merged_within_their_window`) |
| F | `crease_curve` prend toute `std::domain_error` | — | `OutOfBoundsEval<T>` seulement. Effet sur le palier 4 : instrumenté, aucun test de `tests_brep_fillet`, `blend_sections`, `face_blends`, `full_round`, `full_round_sets` n'atteint la prise (0 fois) ; un seul cas l'atteint, le stade au chant décalé de cette PR | `crease_curve_catches_reads_past_bounds_only` (une autre erreur de domaine sort) |
| G1 | Bloc de fermeture recopié dans `merge_primitives` | — | une lambda `merge` commune | tests de fusion existants (disque, tube, stade) |
| G2 | `reduce` suppose une suite de morceaux par face | une face rencontre le milieu en une seule suite d'arêtes (refusé avant sinon) | garde : plus d'un trou dans l'ordre des morceaux, refus « edges apart » ; non atteint (le refus précédent le couvre) | aucun (pas de pièce qui l'atteigne) |
| G3 | Départ au plus petit `EdgeId` | convention | documenté (§ 2.1, guide) ; non changé | — |
| H | Non couvert : plaque à coins arrondis en balayage court, milieu coupé en travers du guide dans une boucle | — | tests ajoutés | `plate_rim_at_three_scales` (10 faces, valide, maillage fermé aux échelles 10⁻³, 1, 10³ ; volume ôté à 8·10⁻¹² du volume donné à 1 et 10³, **3,8·10⁻⁹ à 10⁻³**, cause non cherchée, borne du test 10⁻⁸) ; `stadium_top_cut_across_an_arc` (dessus coupé en travers des deux arcs : 13 faces, 2 tores, même volume à 10⁻⁹) |

## 12. Seconde relecture (c6a2281)

Chaque constat a son test. « Échoue avant » : vérifié en rejouant sans le correctif quand c'était
possible, sinon par construction (le message, la raison ou les ensembles attendus n'existaient pas
avant ; sorties de la relecture à l'appui).

| # | Constat | Cause | Correctif | Test | Échoue avant |
|---|---|---|---|---|---|
| R1 | Nervure droite à bouts arrondis, flancs en 2 ou 3 faces coplanaires donnés en partie : refus « a rounded end of several faces: unify them first » alors que le bout est d'une face (6/6, échelles 1, 100, 1000) | l'essai d'`unify_faces` sur une copie comptait « au plus une face vivante » parmi les faces du bout ; les morceaux de flanc, fondus avec les faces données, disparaissaient | (a) la branche « bout en plusieurs faces » ne se prend que si les faces du bout finissent, d'après `UnifyReport::history`, en **une même** face où rien d'autre n'est fondu ; (b) et surtout, avec C1 ci-dessous, les flancs donnés en partie devant un bout arrondi d'une face sont refusés comme ensemble incomplet (`PartialChain`, faces à ajouter nommées), avant `end_faces` | `straight_rib_rounded_ends_flanks_in_part` (1, 100, 1000 ; flancs en 2 et 3) : `PartialChain`, n − 1 faces nommées par côté, pas de « rounded end of several faces » ; `full_round_sets` rend n/1/n, construit, volume des flancs donnés entiers à 10⁻¹² | par construction (sortie `out-rib.txt` de la relecture : le message était l'autre) |
| C1 | `full_round_sets` devant un bout arrondi : 1/1/1 | la propagation tangente d'un flanc traversait le bout arrondi jusqu'à l'autre flanc ; chaque côté « atteignait » alors l'autre, rien n'était ajouté | `rounded_end_across` : une face le long du milieu dont l'arête avec le milieu va de A à B, tangente en A et en B à ses voisines (`tangent_at`, la lecture de `end_faces`), aux normales opposées en A et B (à `nearly_tangent` près, une fois ôtée leur composante selon la normale du milieu au milieu de AB : demi-cône d'une nervure à dépouille compris, § 12.1 V1), le milieu de AB sur le milieu (`classify`) ; la propagation de chaque côté s'arrête à une telle face, dans `missing_faces` (donc aussi dans le refus `PartialChain` de `fillet_full_round`) | `rounded_end_given_in_part` (mur en L : 3/1/3, les ensembles faits à la main, construit, même nombre de faces et même volume à 10⁻¹² que les ensembles donnés à la main) ; nervure droite (R1) ; bouts plats et boucles inchangés (tous les tests de `sets` et `chain_loops`) | par construction (l'ancien test exigeait l'ancien message ; la relecture et le rapport précédent mesurent 1/1/1) |
| R1' | Conséquence de R1 : le bout en D (un arc et un morceau coplanaire au second flanc, PR 6) était dit « rounded end of several faces: unify them first … a rounded end if it is tangent to both sides » | `unify_faces` fond le morceau avec le flanc, pas avec l'arc : ce n'est pas un bout arrondi en morceaux | refus « several faces at an end … not one rounded end … merge the faces of the end first (unify_faces), then complete the sets » ; le message des deux branches dit maintenant de fondre puis de compléter, conseil vérifié (mur en L au bout en deux arcs, côtés en partie : fondu, `full_round_sets` 3/1/3, construit) | `tests_brep_full_round.rounded_end_refusals` (attente mise à jour ; unifié, le refus « tangent to one side only » est inchangé) ; exemple `full_round_sets.py` (`verify`) | oui (l'attente d'origine échouait sur le nouveau code) |
| R2 | « nearest 9e-06 apart along the guide » pour 6·10⁻⁶ le long du guide | `near − at` projeté sur la tangente du guide : écart au rayon de l'autre flanc | la cassure ramenée sur le guide (`extrema_curve_point`), distance de son pied à la jonction | `breaks_apart_in_the_message` : 6·10⁻⁶ intérieur en premier, 9·10⁻⁶ extérieur en premier, à 2 % ; commentaire corrigé | oui : l'ancienne mesure donne 9·10⁻⁶ et 6·10⁻⁶, hors des 2 % |
| R3 | Branche de `merge_faces` prise pour du bruit d'arrondi (10⁻¹⁹ à 10⁻¹⁴), fenêtre élargie à une période | `past` comptait tout dépassement | dépassement compté au-delà de 64 ulp de la période ou des bornes de la fenêtre (8,9·10⁻¹⁴ sur 2π) : borne d'arrondi, pas tolérance ; 5·10⁻⁶ reste déplacé | `torus_windows_kept_to_their_faces` (stade, 15 cas, fenêtres des tores sous 2π − 0,5) ; `fillets_merged_within_their_window` passe | **non** : relevé (trace), le bruit prend la branche dans les tests de `chain_loops` et `sets`, mais aucune fenêtre élargie ne reste dans un résultat ; aucune pièce trouvée où elle reste (§ 14, point 3). Sur l'anneau du test de fenêtre, des dépassements de 1·10⁻¹¹ à 2·10⁻¹¹ (pcourbes calculées, pas arrondi) élargissent toujours v à une période, sans effet mesuré |
| R4 | Refus de `made_faults` sans forme nommée ; deux limites non écrites | — | les faces du solide donné que coupent les faces fautives nommées (même surface), le défaut de `check` dans le message ; une face donnée déjà fautive : **`given_faults`** dit en tête de tout refus `NonGeneric` « a face given fails check (…): repair it first », la face nommée, le refus d'origine après (aucun refus nouveau : les faces données ne sont contrôlées que quand le congé refuse). Limites écrites ici et dans `limits.md` : contrôle face par face (rien sur la coque) | `side_given_with_a_fault` (stade, pcourbe du bas d'un flanc faussée : le message disait « the blends of the pieces do not join … lower tol » ; il dit maintenant la faute de l'entrée, la face nommée, modèle inchangé) ; `face_off_the_middle_curved` (le gabarit lui-même a une face fautive de 0,15 : le refus le dit maintenant, puis son conseil) | oui pour le message (sortie relevée avant `given_faults`) ; le refus de `made_faults` lui-même n'est atteint par aucune pièce par l'API publique (`made_faults_seen` en interne) |
| R5 | Bout de tube sur B-spline fermée : le message ouvre une voie (« une face par côté ») qu'`unify_faces` n'atteint pas | — | message réduit au congé des arêtes (vérifié construit) | `tube_end_on_a_closed_bspline` : ni « one closed edge » ni « unify_faces » dans le message ; congé des arêtes construit | par construction (le texte ôté était dans le message) |
| R6 | Garde « gaps > 1 » de `reduce` sans test | une face rencontre le milieu en une seule suite d'arêtes, refusé avant sinon | aucun (garde non atteinte : le refus « several edges » précède) | aucun | — |
| P8a | Plaque à l'échelle 10⁻³ : volume ôté à 1,3·10⁻⁷ de la forme fermée | voir § 13 | — | `plate_rim_at_three_scales` | — |
| P8b | Conseil du congé des arêtes sur l'arc ouvert aux cassures à 6 µm (lui-même refusé) | — | aucun refus ne le donne : vérifié à `tol` 10⁻⁶ et 10⁻⁷, refus « lower tol », suivi : construit | `fillets_merged_within_their_window` (bloc de l'arc ouvert) | — |

### 12.1 Vérification finale (d2ef88e)

| # | Constat | Cause | Correctif | Test | Échoue avant |
|---|---|---|---|---|---|
| V1 | Nervure à dépouille (bouts en demi-cône, flancs coupés en 2) : `full_round_sets` rend 1/1/1 dès 1,43° de dépouille (mesuré à 2° et 8°), puis le refus dit « a rounded end in several faces » d'un bout d'une face | `rounded_end_across` comparait les normales du bout en A et B ; sur un demi-cône de dépouille a elles font 180° − 2a, hors de `nearly_tangent` (0,05) dès sin 2a > 0,05 | la face du milieu qui contient le milieu de AB est cherchée d'abord (`classify`, comme avant) ; les normales en A et B sont comparées une fois ôtée leur composante selon la normale du milieu en ce point (une composante restante sous 0,5 : pas un bout) | `rounded_end_drafted_sides_in_part` : dépouilles 0,5°, 2°, 8°, 15° à l'échelle 1, 8° aux échelles 10⁻³ et 10³ : 2/1/2, construit, `check` vrai, volume de la forme fermée de `rounded_end_drafted` à 10⁻⁸ (écarts 1,3·10⁻¹⁰ à 6,9·10⁻¹⁰) | oui : rejoué sans le correctif, 2° rend 1/1/1 puis le refus « a rounded end in several faces » |
| V2 | La parenthèse du second refus (« a rounded end in several faces, the sides given in part up to it ») est affichée aussi pour le bout en D, dont les côtés sont donnés entiers ; et pour un bout plat aux arêtes verticales arrondies (deux quarts de cylindre), où le conseil, suivi, ramenait au même refus | texte fixe, quel que soit ce que l'essai d'`unify_faces` montrait | la parenthèse ne dit que ce que l'essai montre : une face du bout fondue avec un côté (« a face at the end lying on the surface of a side: a side given in part up to the end, or a piece of the end on a side » ; les deux lectures, que l'essai ne distingue pas, sont dites comme telles) ; des faces du bout fondues entre elles (« a rounded end in several faces ») ; aucune des deux : « faces on different surfaces, that unify_faces does not merge » et le seul conseil du congé des arêtes, « under the radii of curvature of the faces of the end » (au-dessus de rc, le congé des arêtes est refusé : « the radius exceeds a radius of curvature ») | `rounded_end_refusals` (bout en D : « a piece of the end on a side », pas « a rounded end in several faces ») ; `flat_end_with_rounded_edges` (rc 0,1 et 0,3 : flancs en morceaux, refus « lying on the surface of a side » ; fondus, refus « on different surfaces », sans « merge … first » ; congé des arêtes à 0,8 min(h, rc) : construit, `check` vrai) | oui : rejoué sans le correctif, 4 vérifications échouent dans les deux tests |
| V3 | Cellule du § 4 restée sur l'ancien conseil (« toutes les faces de chaque côté ») | oubli à la passe précédente | cellule réécrite : fondre puis compléter ; le bout en D ajouté | — (texte) | — |

Faux positifs du relâchement de V1 : un bout qui passait avant passe encore (deux normales opposées
le restent une fois projetées) ; ne passent en plus que les faces dont les normales en A et B,
projetées sur le plan tangent du milieu, sont opposées. Vérifié sans changement : le coude en quart
de cylindre du mur en L (`rounded_end_given_in_part`, l_wall, exemple `full_round_sets.py` : 3/1/3),
les demi-cylindres du stade (`sets_completed`, chaînes et boucles), la nervure droite
(`straight_rib_rounded_ends_flanks_in_part`), et un bout plat aux arêtes verticales arrondies
(`flat_end_with_rounded_edges` : les quarts de cylindre ne sont pas pris pour un bout, leurs
normales étant à 90° ; `full_round_sets` rend les ensembles tels quels, la chaîne de chaque flanc
faisant le tour du bout, comme avant).

## 13. Plaque à l'échelle 10⁻³ (reste de la passe précédente)

Le volume ôté à la plaque est à 1,27·10⁻⁷ de sa forme fermée à l'échelle 10⁻³, contre 2,6·10⁻¹⁰ à
1 et 10³. Mesuré : le volume du **solide donné**, avant tout congé, est déjà à 2,3·10⁻⁷ de sa forme
fermée à 10⁻³ (3·10⁻⁹ à 1, 2·10⁻¹¹ à 10³), et ne change ni avec la boîte des plans (± 100 ou
± 1 à l'échelle de la pièce), ni avec le nombre de points de la quadrature (512 ou 1024), ni avec
`approx_tol` (10⁻⁵ ou 10⁻⁵ k). Ce n'est donc pas le congé : l'écart vient de la construction des
faces planes bordées d'arcs (pcourbes des arcs) ou de `signed_volume` à petite échelle ; non isolé
plus loin dans les quinze minutes. La borne du test (10⁻⁸ du volume donné) est juste et n'a pas été
élargie ; seul son commentaire dit maintenant la cause.

## 14. Points validés (2 déc. 2026)

Les dix décisions du cadrage (§ 9) sont validées ; les sept points ci-dessous le sont aussi,
chacun par « oui », le 2 déc. 2026.

1. **Côtés permutés quand seul le second est fermé le long du milieu** : le bout de tube
   donné dans l'un ou l'autre ordre construit ; `full_round_geometry` rend alors des `EdgeBlend` sur
   les arêtes de M avec `faces2`. *Validé : oui.*
2. **`crease_curve` : une lecture hors des bornes d'une peau (`OutOfBoundsEval`), et elle seule,
   compte comme « pas de pli »** (palier 4, `fillet.h` ; § 11 F). *Validé : oui.*
3. **`merge_faces` déplace la fenêtre d'un paramètre périodique pour tout dépassement au-delà de
   64 ulp de la période** (`unify.h`, commun à `unify_faces` ; § 11 A, § 12 R3) : corrige un défaut
   de master ; le seuil d'arrondi n'a pas de test qui échoue sans lui (aucune pièce où la fenêtre
   élargie par l'arrondi reste dans le résultat). *Validé : oui.*
4. **Contrôle final `made_faults` dans `fillet_full_round`** (environ 5 % du temps), refus qui nomme
   les faces du solide donné ; et **`given_faults`** : tout refus dont une face donnée est déjà
   fautive le dit en tête (sans refuser davantage). *Validé : oui.*
5. **Bout de tube sur B-spline fermée avec l'autre flanc en faces : refusé**, seul conseil le congé
   des arêtes. *Validé : oui, à reprendre avec la PR 7c.*
6. **`full_round_sets` refuse ses entrées fausses** (`InvalidId`) plutôt que de les rendre telles
   quelles. *Validé : oui.*
7. **`full_round_sets` arrête chaque côté à un bout arrondi d'une face** (`rounded_end_across` :
   tangente à ses voisines aux bouts A et B de son arête avec le milieu, le milieu entre A et B, ses
   normales en A et B opposées une fois ôtée leur composante selon la normale du milieu : demi-
   cylindre droit, demi-cône d'une nervure à dépouille, mesuré de 0,5° à 15° ; pas un coude en quart
   de cylindre ni un quart de cylindre de congé d'arête, dont les normales sont à 90°) ; un bout arrondi en plusieurs faces n'est pas reconnu (ensembles rendus tels quels,
   puis refus qui dit quoi faire). *Validé : oui ; le bout en plusieurs faces avec la PR 7c.*
