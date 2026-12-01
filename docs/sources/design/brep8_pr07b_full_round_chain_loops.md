# Palier 8 — PR 7b : congé tritangent sur des ensembles de faces en boucle

| | |
|---|---|
| PR | branche `feat/brep-full-round-chain-loops` (sur master 3fde350) |
| Document de référence | [brep_palier8_face_blends.md](brep_palier8_face_blends.md), § 3, § 7 (ligne 7b) ; PR 7 : [brep8_pr07_full_round_face_sets.md](brep8_pr07_full_round_face_sets.md) ; cadrage validé le 1ᵉʳ déc. 2026 (scénario et dix décisions, § 9) |
| Fichiers | `gbs-brep/full_round.h` (`Chain::loop`, `Chain::swapped`, `chain_setup`, `check_sets`, `setup`, `end_faces`, `piece_setup`, `reduce`, `merge_primitives`, `chain_round` ; `full_round_geometry` à listes et `full_round_sets`, publiques ; `round_a_loop` et `refuse_loop` retirées), `gbs-brep/fillet.h` (`crease_curve`), `tests/tests_brep_full_round_chain_loops.cpp` (nouveau), `tests/tests_brep_full_round_sets.cpp` (deux attentes de refus devenues des constructions ou des refus ordinaires), `python/gbsBindBrepOps.cpp`, `python/tests/test_brep_ops.py`, `docs/sources/brep/reference/python_themes.py` et `python.md` (le nom ajouté), `docs/sources/examples/gbs_examples.py` (galerie), `docs/sources/design/brep_palier8_face_blends.md` (statut, plan, bilan), `docs/sources/brep/limits.md`, `News.md`, cette note |
| Statut | Implémentée ; relecture à faire ; § 10 à valider |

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
cas n'est pas atteint par les pièces, une telle face du milieu étant d'une seule face.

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
compte désormais comme un point non trouvé : pas de pli. La jonction est alors refusée par le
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
  ne s'ajoute, les faces données d'abord. En Python, un tuple de trois listes (le GIL rendu pour la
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
  § 10.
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
  par message interne sur une pièce du scénario (§ 2.5). Point 2 du § 10.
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
| deux côtés fermés le long du milieu avec des ensembles | `NonGeneric` | non atteint par une pièce |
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

**Comptes** (build Release, env `dev-3.13`, OCCT activé, au commit de cette note) :
- ctest `-j8` : **1164/1164**, dont les 4 tests « fast math », les tests `doc_` et `gbs-occt_tests` ;
- `tests_brep_full_round_chain_loops` : 12 cas, 1225 assertions ; `tests_brep_full_round_sets` : 39
  cas ; `tests_brep_full_round` : 69 cas, inchangés ;
- pytest (`python -s -m pytest` sur `python/tests`, le module copié hors du dépôt) : **243 passés**.

Aucun avertissement de compilation nouveau (seul reste celui de `strip` sur le module Python).
`full_round_sets` est ajoutée à `docs/sources/brep/reference/python_themes.py` et la page
`python.md` régénérée (`make_python_reference.py`), comme l'exige `test_python_reference_is_current`.

## 7. Invariants

Garantis par les tests :
- résultat `check` sans défaut, maillage fermé sur toutes les pièces en boucle ;
- congés G1 sous `angular_tol` à leurs jonctions, jonction de fermeture comprise ;
- modèle inchangé après un refus ou un arrêt ;
- `full_round_geometry` et `full_round_sets` ne modifient pas le modèle.

Non garantis :
- la couture d'un côté fermé qui n'est pas le premier est déplacée au départ de la boucle par la
  permutation des côtés ; avec deux côtés fermés et des ensembles, refusé ;
- le volume des pièces sans forme fermée (stade au chant décalé) n'est qu'encadré.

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

## 10. Points à valider

1. **Côtés permutés quand seul le second est fermé le long du milieu.** Le bout de tube donné
   (flanc en faces, flanc fermé) construit comme dans l'autre ordre ; la contrepartie est que
   `full_round_geometry` à listes rend alors des `EdgeBlend` sur les arêtes de M avec `faces2`
   (documenté). *Recommandé : oui* (l'utilisateur n'a pas à connaître la couture ; l'alternative,
   un refus « donnez le côté fermé en premier », a été écrite et vérifiée, puis remplacée).
2. **`crease_curve` : une lecture hors des bornes d'une peau compte comme un point non trouvé**
   (palier 4, `fillet.h`). Cela change une exception interne en refus propre sur les chaînes de
   congés d'arêtes aussi. *Recommandé : oui.*
