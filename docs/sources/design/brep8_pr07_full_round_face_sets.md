# Palier 8 — PR 7 : congé tritangent sur des ensembles de faces

| | |
|---|---|
| PR | branche `feat/brep-full-round-face-sets` (sur master 91ae6fb) |
| Document de référence | [brep_palier8_face_blends.md](brep_palier8_face_blends.md), § 3, § 7 (ligne 7), § 8 question 6 ; cadrage validé le 30 nov. 2026 (scénario et onze décisions, § 9) |
| Fichiers | `gbs-brep/full_round.h` (`missing_faces`, `refuse_missing`, `end_faces`, `Chain`, `chain_setup`, `Piece`, `Range`, `piece_setup`, `side_along`, `pieces_of`, `reduce`, `merge_primitives`, `chain_round` ; `geometry` sur une plage du guide), `tests/tests_brep_full_round_sets.cpp` (nouveau), `tests/tests_brep_full_round.cpp` (une attente de refus), `tests/tests_brep_stop.cpp`, `docs/sources/brep/examples/full_round.py` (un message de refus rendu faux), `gbs-occt/tests/tests_brep2_occt.cpp`, `python/gbsBindBrepOps.cpp` (docstring), `python/tests/test_brep_ops.py`, `docs/sources/examples/gbs_examples.py` (galerie), `docs/sources/design/brep_palier8_face_blends.md` (statut, plan, bilan), `docs/sources/brep/limits.md`, `News.md`, cette note |
| Statut | Implémentée ; à relire |

## 1. Objectif

`fillet_full_round` prend, comme sa signature le permettait déjà, **plusieurs faces de chaque
côté et au milieu**, chaque ensemble joint en tangence. Cela couvre le flanc d'un mur en L ou en S
fait de plans et de cylindres, le dessus d'une nervure en plusieurs carreaux, une aube importée en
carreaux. Jusqu'ici, toute liste de plus d'une face était refusée d'entrée, sans nommer de face. Si
l'utilisateur ne donnait qu'une face par côté, les refus étaient trompeurs : D2 à D5 du cadrage.

Le point dur est que les cassures des trois ensembles ne tombent pas aux mêmes endroits le long
du guide. Sur l'aube coupée à mi-envergure, elles sont à 2,5·10⁻³ l'une de l'autre côté guide et à
1,3·10⁻² de l'autre côté, pour une tolérance de 10⁻⁶. Le palier 4 ne sait pas le faire non plus :
une chaîne de congés d'arêtes dont le contact franchit une cassure oblique est refusée (« a contact
ends inside a face »).

## 2. Démarche

### 2.1 Morceaux

```
 guide (M ∩ F1), une chaîne d'arêtes         a        b   c        d
 ───────────●────────────────────────────────┼────────┼───●────────┼───────────●
            sommet                            │        │   sommet   │
 F1 :   F1a ................................. │ F1a .. │ F1b ...... │ F1b ......  (le contact passe sur F1b en c' < c :
 M  :   Ma  ..................................│........│ ........ Mb ............  un morceau [c', c] où F1b porte le contact)
 F2 :   F2a ..................... F2b ........│ .......│...........│ F2b .......
          morceau 1                morceau 2    ...
```

Un **morceau** est une plage du guide, sur une seule de ses arêtes, où une même face de chaque
ensemble porte le contact de la boule. On part des arêtes du guide : F1 et M sont les faces le
long de l'arête, F2 est la face de l'arête M ∩ F2 que coupe le plan de la station du milieu. Puis
chaque morceau est marché : c'est la marche d'une face, sur les supports de ses trois faces
prolongés. On le coupe là où un contact quitte sa face. La coupe est d'abord encadrée par 33
stations, puis bissectée : on teste si la face tient le contact, à `tol` puis à `tol` / 1000. Au-delà
de la coupe, le morceau prend la face voisine, de l'autre côté de l'arête la plus proche du contact.
On recommence jusqu'à ce que plus rien ne change : deux ou trois tours suffisent sur les pièces des tests.

Pourquoi ne pas faire changer de face le contact dans la station elle-même ? Parce que chaque
morceau est alors **le congé de trois faces**, avec toute la machinerie des PR 3 à 6 : la marche,
les surfaces exactes, les refus de repli, les contrôles. Seule `geometry` change : elle prend une
plage [ta, tb] du guide (`Range`), et ne prolonge qu'aux vrais bouts de la chaîne. Le contact
juste au-delà de la coupe est sur le support prolongé de sa face. C'est exactement là que la
bissection le cherche : à la coupe, la boule touche les deux faces jointes en tangence.

Quand la face d'un ensemble ne longe pas l'arête du guide (F1b sur [c', c]), elle est vue comme
un côté le long de cette arête (`side_along`). Pour cela, l'arête est projetée sur le support
prolongé de la face, et la direction qui s'éloigne de l'arête est celle de la face du même
ensemble qui la longe.

### 2.2 La copie réduite

C'est la « réduction de M » du plan, généralisée (`reduce`, à la place de `collapse`) :

1. chaque arête du guide est coupée là où deux morceaux se rejoignent (`split_edge`) ;
2. sur chaque face d'un côté, la suite de ses arêtes le long de M est remplacée par les morceaux
   du guide dont elle porte le contact, dans le sens de la face. Côté F2, ce sont les arêtes de M
   avec F2, comme dans `collapse`. Côté F1, un morceau du guide passe à la face suivante de F1 là
   où le contact y passe. Sa pcourbe est celle de l'ancienne arête quand elle existe. Sinon, c'est
   la projection sur la face, dans les bornes de sa surface : côté F2, celle du point de l'ancienne
   arête dans le plan de la station ;
3. chaque arête entre deux faces d'un côté est mise, à son bout sur M, sur le sommet où les
   contacts passent d'une face à l'autre ;
4. les faces de M sont ôtées ; leurs arêtes aux bouts de la chaîne sont réduites aux sommets du
   guide.

La copie a la topologie dont les congés des morceaux ont besoin : une chaîne d'arêtes tangentes,
avec une seule face de chaque côté par arête. Près du guide, sa géométrie n'est pas celle d'un
solide : une arête rattachée à un sommet qui n'est plus sur sa courbe, une pcourbe ramenée dans
les bornes. `collapse` acceptait déjà cette fiction côté F2, d'une largeur de M. Ce qu'elle
touche disparaît avec le congé. La copie est effacée.

### 2.3 Le congé et la fusion

Les congés des morceaux forment une chaîne de congés d'arêtes tangentes (`blend_detail::blend`).
Ils se rejoignent à chaque sommet par la jonction du palier 4. Chaque géométrie est celle de son
morceau, calculée sur le solide donné ; elle est recalculée si `blend` demande d'autres options
(prolongement). Aux bouts de la chaîne, la fin libre et la calotte (PR 6) restent celles d'une
face : les ensembles aux deux bouts sont évalués par `end_faces`, extrait de `setup`.

Les congés de morceaux voisins sur une même primitive (même cylindre, même tore) sont fusionnés
(`merge_faces`, question 3). Leurs arêtes de contact sont rejointes là où elles se suivent sur une
même face (`join_edges`). Un dessus coupé en oblique donne ainsi un seul cylindre, comme
`unify_faces` sur le dessus avant le congé. Les peaux B-spline voisines ne sont pas fusionnées.

### 2.4 L'ensemble incomplet

`missing_faces` cherche les faces qui prolongent un ensemble en tangence le long de M :

- une face voisine d'une face de M, tangente à elle le long de leur arête : **le milieu
  continue** ;
- une face voisine de M, tangente à une face d'un côté le long d'une arête : **ce côté
  continue**, à une condition. Ses arêtes avec M ne doivent pas rejoindre les arêtes entre M et
  l'autre côté. Les faces jointes en tangence à chaque ensemble sont prises en compte, données ou
  non. Une face tangente aux deux côtés (bout arrondi), ou dont l'arête avec M rejoint l'autre
  côté (bout tangent d'un seul côté, bout en D), est une face de bout : elle n'est pas ajoutée.

On répète jusqu'à ce que rien ne soit ajouté. S'il manque des faces, le refus les nomme, ensemble
par ensemble : « add to faces1 FaceId(7) and FaceId(6); and to faces2 FaceId(3) and FaceId(4) ».
La vérification vaut aussi pour une face par ensemble. Elle remplace les diagnostics faux :

| Cadrage | Cas | Avant | Maintenant |
|---|---|---|---|
| D2 | mur en L, un plan par côté | « a rounded end of several faces: unify them first » (`unify_faces` ne fait rien) | les quatre faces à ajouter ; ajoutées, construit |
| D3 | dessus en bosse ou en oblique, un carreau | « a chain of tangent edges blended in part (blend the whole chain) » | les carreaux à ajouter au milieu ; ajoutés, construit |
| D4 | aube en carreaux, ceux du bas | « a blend at a vertex of more than three edges does not meet an edge round it » | les trois carreaux du haut ; ajoutés, construit |
| D5 | paroi au chant en stade, un plan par côté | « a middle face with holes (not handled: split it) » | les six faces à ajouter ; ajoutées, le refus de la boucle (PR 7b) et son conseil, suivi, construit |
| D1 | toute liste de plusieurs faces | refus sans face nommée | construit, ou un des refus ci-dessus |

### 2.5 Ce qui a été décidé sans être soumis

- Le contact de M passe aussi d'une face à l'autre ailleurs qu'aux sommets du guide. On coupe
  alors un morceau, pour que la boule touche la bonne face de M. Une peau a donc une face de plus,
  comme sur l'aube coupée (§ 9, point 12).
- La vérification des ensembles incomplets passe aussi par le chemin d'une face par ensemble. Elle
  ne change que des appels refusés jusqu'ici (§ 5).
- Un côté de plusieurs faces non jointes en tangence est refusé avec le message et le code
  (`InvalidId`) de `fillet_faces`.

## 3. Écarts au document du palier et au cadrage

- **Aube coupée : 11 faces, pas 8.** Le cadrage annonçait 8 → 8 faces, soit deux faces de congé.
  La décision 3 (une face par tronçon) en donne plus : les cassures des deux côtés et celle du
  milieu font cinq morceaux. Ce sont des peaux B-spline, donc non fusionnées. Le volume est celui
  de l'aube entière (§ 6).
- **Volumes de référence.** Les volumes du cadrage sont atteints à 2·10⁻¹⁰. Mais `signed_volume`
  se trompe sur les solides donnés : de 2,9·10⁻⁸ sur le mur en L, de 3,8·10⁻⁹ sur la bosse
  (faces sur les arcs du profil). C'est le défaut d'intégration connu du bilan du palier. Les tests
  prennent donc le volume du solide donné en forme fermée.
- **Bout en D** (une face de bout tangente à un côté, avec l'autre côté en deux faces) : le refus
  reste celui de la PR 6 (« a rounded end of several faces: unify them first »), comme son test.
  La face coplanaire au second flanc n'est pas proposée à l'ajout, car son arête avec M rejoint la
  face de bout tangente au premier côté.

## 4. Refus

Le modèle est inchangé après chaque refus. Chaque conseil est suivi à la lettre dans un test :

| Refus | Code | Conseil suivi |
|---|---|---|
| un ensemble qui s'arrête dans une chaîne tangente | `NonGeneric` | les faces nommées ajoutées : construit (mur en L, bosse, aube), ou le refus suivant annoncé (paroi en stade : la boucle) |
| les faces d'un côté non jointes en tangence | `InvalidId` | — (le message de `fillet_faces`) |
| les faces du milieu non jointes en tangence (un faîte) | `NonGeneric` | congé des arêtes du milieu avec les côtés sous la demi-largeur : construit |
| des ensembles en boucle (PR 7b) | `NonGeneric` | congé des arêtes du dessus sous la demi-largeur : construit |
| la même face des deux côtés avec des ensembles | `NonGeneric` | `unify_faces`, une face chacun : construit |
| une face du milieu trouée, une arête du milieu avec une face qui n'est d'aucun ensemble, un milieu qui finit en pointe, un guide qui fait un coude, un milieu convexe d'un côté et concave de l'autre | `NonGeneric` | ceux d'une face, mêmes messages ; non exercés avec des ensembles |
| internes : des contacts qui passent de face en face sans se stabiliser, une face d'un côté le long de M qui ne porte aucun contact, une arête entre deux faces d'un côté que les contacts ne franchissent pas, un guide qui bifurque | `NonGeneric` | « not handled » ; non rencontrés |
| les fins aux bouts de la chaîne (bout tangent d'un seul côté, bout arrondi refusé, bout en plusieurs faces) | `NonGeneric` | ceux de la PR 6, par `end_faces` ; testés par une face |

## 5. Ce qui change pour un appelant

- **Rien dans l'API.** `fillet_full_round(m, s, faces1, middle, faces2, options)` en C++ comme en
  Python ; `full_round_geometry` prend toujours une face de chaque.
- Les appels avec des listes de plus d'une face, tous refusés jusqu'ici, construisent le congé
  quand les ensembles sont complets et en chaîne ouverte.
- Avec une face par ensemble, quatre refus changent de message (D2 à D5). Un appel qui construisait
  le congé le construit toujours : `missing_faces` n'ajoute pas une face de bout, et les 69 cas de
  `tests_brep_full_round` passent. Une seule attente change, et c'est un refus : un côté
  {flanc, plaque} donne maintenant le refus de tangence, en `invalid_id`, au lieu de « several
  faces ». Le bout en D garde le sien (§ 3). Il en va de même pour l'exemple du guide
  `full_round.py`.

## 6. Tests

| Test | Attendu | Mesuré |
|---|---|---|
| mur en L, flancs plan–cylindre–plan, coude concentrique (`l_wall`) | 12 faces, deux cylindres et un tore exacts, jonctions G1 sous `angular_tol` ; volume ôté r² (2 − π/2)(2L + (ρ + w/2) π/2) = 0,159972133404 à 10⁻⁹ (tol = 10⁻⁷) | 1,9·10⁻¹⁰ ; 38 ms |
| même mur, bout en demi-cylindre (`l_wall_rounded_end`) | 13 faces, un quart de sphère ; + π r³/6 = 0,168153364273 à 10⁻⁹ | 2,3·10⁻¹⁰ |
| coude extérieur décalé de 0,1 (`l_wall_breaks_apart`) | les cassures de F2 à des stations différentes de celles du guide : valide, cinq congés en chaîne G1, volume sous celui du coude concentrique | 14 faces, 5 congés ; 120 ms |
| dessus en trois carreaux : plat, arc de rayon 1 sur 30°, rampe (`hump`) | 8 faces, cylindre–tore–cylindre exacts, G1 ; volume A (1 + θ (R − d) + ℓ₃) = 0,087414065828 à 10⁻⁹ | 7,7·10⁻¹¹ ; 22 ms |
| dessus coupé en oblique de x = 1,2 à x = 1,8 (`oblique_middle`) | même solide que `unify_faces` puis une face : mêmes faces (6), un seul cylindre, volume à 10⁻⁹ | 2·10⁻¹⁵ |
| aube coupée à v = 1/2 sur ses trois faces (`blade_in_patches`) | valide ; volume de l'aube entière au défaut d'approximation près, l'écart qui diminue avec `approx_tol` ; congés G1 | 11 faces, 5 congés, 4 jonctions G1 ; écart 9,4·10⁻⁹ (1,3·10⁻⁹ à `approx_tol` = 10⁻⁷) ; 145 ms (30 ms entière) |
| ensembles incomplets (`incomplete_sets`) | le refus nomme les faces ; ajoutées comme il le dit, construit (mur en L : un plan par côté, une face par côté ; bosse : chaque carreau seul ; aube : les carreaux du bas) ; modèle inchangé | vérifiés |
| refus (`refusals`) : paroi au chant en stade, faîte | les faces à ajouter, puis la boucle refusée ; conseils suivis, construits | vérifiés |
| même face des deux côtés en morceaux (`one_face_on_both_sides_in_pieces`) | refus ; `unify_faces`, construit | vérifié |
| une face par ensemble (`tests_brep_full_round`, 69 cas) | inchangé, une attente de refus mise à jour | 69/69 |
| arrêt (`tests_brep_stop.blends`) | le mur en L : arrêt avant, à chaque point, rappel qui lève, puis succès ; modèle intact | 8 points d'arrêt |
| OCCT (`tests_brep2_occt.full_round_face_sets`) | le mur abaissé aux centres fusionné avec le tube (deux cylindres et un quart de tore) ; volume relu par OCCT à 10⁻⁸ en relatif, validité | vérifié |
| Python (`test_fillet_full_round_face_sets`) | le scénario : 12 faces, un tore, le volume ; le refus d'un côté partiel, ses faces | vérifié |
| galerie (`full_round_l_wall`, via `test_examples.test_fillets`) | le mur en L à bout arrondi : valide, maillage fermé, volume à 10⁻⁶ en relatif | vérifié |

**Comptes** (build Release, env `dev-3.13`, OCCT activé, sur ddf4906 et l'exemple du guide corrigé) :
- ctest `-j8` : **1121/1121**, dont les 8 tests « fast math », les 44 tests `doc_` et
  `gbs-occt_tests` ;
- `tests_brep_full_round_sets` : 9 cas ; `tests_brep_full_round` : 69 cas ;
- pytest (`python -s -m pytest` sur `python/tests`, le module copié hors du dépôt) : **240 passés**.

Aucun avertissement de compilation nouveau ; seul reste celui de `strip` sur le module Python,
qui vient de l'outillage.

## 7. Invariants

Garantis par les tests :
- résultat `check` sans défaut sur toutes les pièces ;
- congés en chaîne G1 sous `angular_tol` à leurs jonctions ;
- modèle inchangé après un refus ;
- la copie réduite effacée, et rien d'autre ne reste dans le modèle que le résultat.

Non garantis :
- la copie réduite n'est pas un solide valide (§ 2.2) : elle n'existe que le temps du congé ;
- un ensemble dont une face longe M sans jamais porter de contact (une face en biseau plus étroite
  que la boule) est refusé, pas englouti.

## 8. Estimation

| Partie | Prévu (h) | Passé (h, environ) |
|---|---|---|
| `setup` à ensembles, ensemble incomplet, extraction de `end_faces` | 3 | 2,5 |
| morceaux : marche sur une plage, coupe, côtés vus le long d'une autre arête | 3 à 4 | 3 |
| copie réduite, des deux côtés | 4 | 2,5 |
| chaîne de congés, fusion des primitives | 2 à 3 | 1 |
| tests C++, Python, OCCT, galerie, note, News | 4 | 4 |
| **Total** | **16 à 18** | **≈ 13** |

## 9. Points à valider

**Décisions du cadrage, validées le 30 nov. 2026** (toutes appliquées) :

1. Ensembles explicites ; un ensemble incomplet est refusé en nommant les faces à ajouter, sans
   propagation automatique. Fait (§ 2.4).
2. API inchangée ; `full_round_geometry` à listes en PR 7b. Fait.
3. Une face de congé par tronçon, puis fusion des voisines sur une même primitive. Fait (§ 2.3).
4. Réduction des cassures désalignées sur la copie, des deux côtés. Fait (§ 2.2). `blend` accepte
   la copie réduite : l'aube coupée est construite.
5. Chaque ensemble joint en G1, M compris ; un faîte refusé. Fait.
6. Fins libres et calottes aux bouts de la chaîne inchangées ; une face de bout en plusieurs faces
   en PR 7b. Fait.
7. Boucles en chaîne en PR 7b, refusées en PR 7 avec un conseil vérifié. Fait.
8. Pas de déplacement de couture avec des ensembles. Fait : la boucle est refusée avant.
9. Refus « ensemble incomplet » dans la PR 7, à la place de D2 à D5. Fait.
10. Même face des deux côtés : seulement avec une face par ensemble ; sinon refusée, avec le
    conseil vérifié (`unify_faces`). Fait.
11. Résultat : `SolidId`. Fait.

**Points nouveaux** (recommandation, puis la question) :

12. **Le contact de M qui change de face ailleurs qu'aux sommets du guide coupe aussi un
    morceau** (§ 2.5). Une peau a alors une face de plus : l'aube coupée a cinq congés. *Recommandé :
    oui.* C'est la seule façon, dans un morceau à trois faces, que la boule touche la vraie face de
    M. Sinon, elle toucherait le support prolongé de l'autre face, faux dès que les deux faces
    diffèrent en courbure. Les primitives sont fusionnées de toute façon. Faire passer le contact
    de M de face en face à l'intérieur d'une station est possible, mais c'est un autre chantier.
    *Accepter cinq faces de congé sur l'aube coupée ?*
13. **Le bout en D garde le refus de la PR 6** (§ 3). Il n'est pas proposé d'ajouter la face
    coplanaire au second flanc. *Recommandé : oui.* L'ajouter mènerait au refus « tangent d'un seul
    côté » sans rien construire. Le conseil de la PR 6 (`unify_faces`) mène au même refus,
    explicite. *Garder le refus de la PR 6 pour ce cas ?*
