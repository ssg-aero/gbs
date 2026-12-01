# Palier 8 — PR 7 : congé tritangent sur des ensembles de faces

| | |
|---|---|
| PR | branche `feat/brep-full-round-face-sets` (sur master 91ae6fb) |
| Document de référence | [brep_palier8_face_blends.md](brep_palier8_face_blends.md), § 3, § 7 (ligne 7), § 8 question 6 ; cadrage validé le 30 nov. 2026 (scénario et onze décisions, § 9) |
| Fichiers | `gbs-brep/full_round.h` (`missing_faces`, `refuse_missing`, `end_faces`, `Chain`, `chain_setup`, `Piece`, `Range`, `piece_setup`, `side_along`, `pieces_of`, `reduce`, `merge_primitives`, `chain_round`, `check_given`, `check_sets`, `inward`, `nearly_tangent_end`, `runs_off`, `full_round_reason` ; `geometry` sur une plage du guide), `gbs-brep/unify.h` (`join_smooth_edges` : sommets `only`, ajout non cassant), `tests/tests_brep_full_round_sets.cpp` (nouveau), `tests/tests_brep_full_round.cpp` (une attente de refus), `tests/tests_brep_stop.cpp`, `docs/sources/brep/examples/full_round.py` (un message de refus rendu faux), `gbs-occt/tests/tests_brep2_occt.cpp`, `python/gbsBindBrepOps.cpp` (docstring), `python/tests/test_brep_ops.py`, `docs/sources/examples/gbs_examples.py` (galerie), `docs/sources/design/brep_palier8_face_blends.md` (statut, plan, bilan), `docs/sources/brep/limits.md`, `News.md`, cette note |
| Statut | Implémentée ; relectures et vérifications traitées (§ 10 à 10 sexies) ; § 9 validé le 1ᵉʳ déc. 2026 |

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
stations, puis bissectée sur le côté du contact par rapport à l'arête qu'il franchit (`inward` :
sa distance signée à la courbe de l'arête, positive vers l'intérieur de la face). La précision est
alors celle de la station, et non la tolérance de l'arête : `classify` tolère 10⁻⁶ sur l'arête d'une
coupe (relecture, constat 2). Au-delà de la coupe, le morceau prend la face voisine, de l'autre côté
de l'arête la plus proche du contact. On recommence jusqu'à ce que plus rien ne change : deux ou
trois tours suffisent sur les pièces des tests.

**Cassures presque alignées** (relectures, constats 1 et 2). Deux cassures à `tol` ou moins
l'une de l'autre forment un seul endroit : la face tient le contact à `tol` / 10 près de son bord
(`holds`). Plus loin, chaque cassure est un bout de morceau.

Les congés d'arêtes du palier 4 posent un sommet de joint sur une arête de face quand il en est à
moins de 100 `tol` (`cut_face`, `put_on_boundary`). Entre `tol` et 200 `tol`, ils refusent donc,
ou recollent le joint sur l'arête. Ce recollage décale le sommet de l'écart ε et tourne les
congés de ε/R : le support du voisin prend la place de la face cédée sur ε, et les normales
s'écartent de ε/R, pas de ε²/2R.

La première version de cette passe rendait ces morceaux à leurs voisins. La seconde relecture a
montré que le congé perdait alors la continuité G1, sans refus, sur une cassure courbe (le coude
du mur en L décalé de 30 à 100 `tol`). Elle a aussi montré qu'une face étroite d'un ensemble était
refusée. Cette fusion est retirée.

À la place, **chaque solide rendu est contrôlé** (`chain_round`) :
- les congés des morceaux sont tangents entre eux à `angular_tol` près, sur 9 points de chaque
  arête congé-congé ;
- chaque bout d'arête est à 2 `tol` au plus de son sommet. C'est l'écart géométrique, et non la
  tolérance stockée du sommet ;
- un résultat qui manque l'un ou l'autre est refusé.

Ce refus, et celui des congés eux-mêmes (« a contact ends … », « do not bound a band »), disent
quoi faire, les faces nommées :
- abaisser `tol` sous ε / 200 : les cassures sont alors écartées pour les congés ;
- ou abaisser `approx_tol` sous R · `angular_tol` quand les peaux, à `approx_tol`, tournent de plus
  que `angular_tol` ;
- ou, quand une face d'un ensemble est plus étroite que les cassures qui l'entourent, la fondre
  avec ses voisines (`unify_faces`).

Restent aussi les refus suivants :
- une arête du guide de 100 `tol` ou moins (le dessus et le premier flanc cassés presque au même
  endroit) : les congés d'arêtes de cette chaîne sont refusés de la même façon (palier 4). Le
  message nomme les faces et conseille `unify_faces`, ou de déplacer la cassure ;
- la bande refusée mesurée est au § 6 (balayages).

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
même face, aux seuls sommets de la fusion : `join_edges` (même courbe), puis `join_smooth_edges`
(courbes qui se suivent en tangence), auquel une liste de sommets `only` a été ajoutée, non
cassante, comme celle de `join_edges` (relecture, constat 3). Un dessus coupé en oblique donne ainsi un seul cylindre, comme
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
La vérification vaut aussi pour une face par ensemble. Le message a une forme stable : « add to
faces1 FaceId(i), FaceId(j); and to middle …; and to faces2 … ». `shapes` donne les faces dans cet
ordre : celles de faces1, puis du milieu, puis de faces2. La raison est `PartialChain`. Quand les
ensembles complétés feraient le tour d'une boucle (PR 7b), le refus le dit tout de suite. Pour
`full_round_geometry`, qui ne prend qu'une face par ensemble, le message dit de passer les
ensembles à `fillet_full_round` en nommant les faces. Deux autres cas sont vérifiés avant :
- **la même liste de faces des deux côtés** : un message propre à ce cas ;
- **une face d'un côté qui passe d'un côté à l'autre en tangence** (ses normales opposées le long
  de ses arêtes tangentes avec les deux côtés) : c'est un bout arrondi mis dans un ensemble. Le
  refus la nomme et dit de la laisser dehors.

`missing_faces` ne couvre que les faces voisines du milieu. Un côté donné en partie loin du milieu
(une bande du flanc le long du dessus, donnée seule) donne le refus « a contact runs off its face »
d'une face par ensemble. Ce refus nomme maintenant les faces jointes en tangence à ce côté et dit
de les ajouter (`runs_off`), dans la même forme. Ces faces ne sont pas ajoutées d'office :
compléter un côté loin du milieu (le flanc jusqu'au congé du pied et la plaque) refuserait des
congés qui se construisent aujourd'hui.

La vérification remplace les diagnostics faux :

| Cadrage | Cas | Avant | Maintenant |
|---|---|---|---|
| D2 | mur en L, un plan par côté | « a rounded end of several faces: unify them first » (`unify_faces` ne fait rien) | les quatre faces à ajouter ; ajoutées, construit |
| D3 | dessus en bosse ou en oblique, un carreau | « a chain of tangent edges blended in part (blend the whole chain) » | les carreaux à ajouter au milieu ; ajoutés, construit |
| D4 | aube en carreaux, ceux du bas | « a blend at a vertex of more than three edges does not meet an edge round it » | les trois carreaux du haut ; ajoutés, construit |
| D5 | paroi au chant en stade, un plan par côté | « a middle face with holes (not handled: split it) » | les six faces à ajouter ; ajoutées, le refus de la boucle (PR 7b) et son conseil, suivi, construit |
| D1 | toute liste de plusieurs faces | refus sans face nommée | construit, ou un des refus ci-dessus |

Une face donnée deux fois compte pour une : l'aiguillage vers le chemin des ensembles se fait sur
les faces distinctes (relecture, constat 8).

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
| un ensemble qui s'arrête dans une chaîne tangente (raison `PartialChain`) | `NonGeneric` | les faces nommées ajoutées : construit (mur en L, bosse, aube) ; quand les ensembles complétés font le tour d'une boucle, le refus de la boucle tout de suite |
| `full_round_geometry`, un côté qui continue | `NonGeneric` | les ensembles nommés passés à `fillet_full_round` : construit |
| la même liste de faces des deux côtés | `NonGeneric` | — (un message propre à l'erreur) |
| un bout arrondi mis dans un ensemble | `NonGeneric` | la face nommée laissée dehors : construit |
| un contact qui sort d'un côté donné en partie loin du milieu | `NonGeneric` | les faces jointes en tangence nommées ajoutées : le refus suivant, celui de la bande sans contact |
| une face d'un côté le long du milieu sans contact (une bande), une face d'un côté qui tient un contact sans atteindre le milieu (un V) | `NonGeneric` | `unify_faces` : construit |
| deux cassures à 100 `tol` près sur une arête du guide | `NonGeneric` | `unify_faces` : construit |
| un morceau de 100 `tol` à 1 % près au bout d'une arête du guide | `NonGeneric` | `tol` relevé comme dit : construit |
| un bout presque tangent aux deux côtés au bout de la chaîne | `NonGeneric` | le message de la PR 6, `angular_tol` et `tol` relevés comme dit : construit |
| les faces d'un côté non jointes en tangence | `InvalidId` | — (le message de `fillet_faces`) |
| les faces du milieu non jointes en tangence (un faîte) | `NonGeneric` | congé des arêtes du milieu avec les côtés sous la demi-largeur : construit |
| des ensembles en boucle (PR 7b) | `NonGeneric` | congé des arêtes du dessus sous la demi-largeur : construit |
| la même face des deux côtés avec des ensembles | `NonGeneric` | `unify_faces`, une face chacun : construit |
| une face du milieu trouée, une arête du milieu avec une face qui n'est d'aucun ensemble, un milieu qui finit en pointe, un guide qui fait un coude, un milieu convexe d'un côté et concave de l'autre | `NonGeneric` | ceux d'une face, mêmes messages ; non exercés avec des ensembles |
| internes : des contacts qui passent de face en face sans se stabiliser, une arête entre deux faces d'un côté que les contacts ne franchissent pas, un guide qui bifurque | `NonGeneric` | congéer les arêtes du milieu ; non rencontrés |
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
| refus (`refusals`) : paroi au chant en stade, faîte | la boucle refusée dès le premier refus ; conseils suivis, construits | vérifiés |
| même face des deux côtés en morceaux (`one_face_on_both_sides_in_pieces`) | refus ; `unify_faces`, construit | vérifié |
| cassures proches, nervure (`breaks_near_one_another`) : flancs, dessus (arête courte du guide), face étroite ; ε de 0,1 à 1000 `tol` ; `tol` 10⁻⁶ et 10⁻⁵ relatifs ; échelles 10⁻³, 1, 10³ (162 cas) | construit dans les tolérances, ou refus dont le conseil, suivi une fois, construit dans les tolérances ; volume de la forme fermée à 10 `tol` | 67 construits d'emblée, 24 après `tol` abaissé, 71 après `unify_faces` |
| cassures proches, mur en L à coude décalé (`curved_breaks_near_one_another`) : δ de 0,1 à 1000 `tol`, mêmes `tol` et échelles (54 cas) | idem ; écart des sommets sous 3 `tol` + `approx_tol` ; volume sous celui du coude concentrique de 0,1 δ au plus | 31 construits d'emblée, 23 après `tol` abaissé ; angle au plus 5,4·10⁻⁶ ; écart au plus 12 `tol` (échelle 10³, peaux, `approx_tol` = 10 `tol`) |
| aube à bord d'attaque G1 en carreaux (`blade_with_a_tangent_leading_edge`) | 11 faces, valide, volume de l'aube entière | vérifié |
| bosse courbe tenant un contact (`face_off_the_middle_curved`) | refus nommant les faces, `unify_faces`, construit | vérifié |
| aube coupée à v = 0,95 (`blade_cut_near_its_tip`) | refus « runs off », conseil `unify_faces` suivi, construit | vérifié |
| cassures du dessus et du premier flanc à ε (`breaks_nearly_aligned_on_the_guide`) | refus nommant les faces du dessus, sans message interne ; `unify_faces`, construit | vérifié |
| flanc coupé en oblique (`crossing_found_precisely`), tol 10⁻⁷ et 10⁻⁸ | sommet sur la coupe à `tol` / 10, volume à 10⁻⁹, construit à 10⁻⁸ | vérifiés |
| arêtes de contact rejointes (`contacts_joined_when_merged`) | mêmes sommets et arêtes que la pièce au dessus unifié d'abord (8 et 12) | vérifié |
| aube à bande étroite (`blade_narrow_band`), bande de 10⁻³, 3·10⁻³, 10⁻² en v | construit, valide | vérifié (avant : « Surface V eval … out of bounds ») |
| bout presque tangent au bout d'un mur en L (`nearly_tangent_end`) | le refus de la PR 6 avec `angular_tol` et `tol` ; relevés comme dit, construit, une sphère | vérifié |
| bande le long du dessus (`band_without_contact`) | refus nommant la bande, dans les deux ordres ; `unify_faces`, construit ; la bande seule : les faces à ajouter, puis le refus de la bande | vérifiés |
| V coupé dans un flanc (`face_off_the_middle_holding_a_contact`) | refus nommant le V ; `unify_faces`, construit | vérifié |
| face donnée deux fois (`face_given_twice`) | le bord d'un disque `{rim, rim}` : construit, comme `{rim}` | vérifié |
| `full_round_geometry`, une face par ensemble (`geometry_of_one_face_each`) | pas de conseil d'ajout ; `fillet_full_round` avec les ensembles, construit | vérifié |
| bout arrondi mis dans un ensemble (`rounded_end_in_a_set`) | refus nommant la face, « leave it out » ; sans elle, construit | vérifié |
| même ensemble des deux côtés (`same_set_on_both_sides`) | message propre | vérifié |
| paroi en stade, un plan par côté (`loop_said_at_once`) | la boucle dite au premier refus | vérifié |
| raisons (`reasons`) | ensemble incomplet : `PartialChain` ; contact hors de sa face : `Unspecified` (PR 3) | vérifiés |
| sommet d'entrée à 3·10⁻⁷ à 3·10⁻⁵ de ses arêtes, loin du congé (`input_entities_off_far_from_the_fillets`) | construit aux options par défaut, volume de la forme fermée | vérifié (refusé sur 380df84) |
| mur en L, `tol` 10⁻⁵, coude décalé de 10 `tol` (`check_refuses_what_it_should`) | refusé par le contrôle seul (G1 à 7·10⁻⁵ sinon) ; conseil suivi une fois, construit dans les tolérances | vérifié ; échoue sans le contrôle |
| mur en L, coude décalé de 1 `tol`, `tol` 10⁻⁵ et 10⁻⁷ (`breaks_within_tol_one_place`) | construit d'emblée | vérifié ; échoue avec `holds` à `tol`/10 |
| mur en L à l'échelle 10³ aux options par défaut, coude décalé de 0,01, 1, 10 (`scale_1e3_at_the_default_options`) | construit, ou conseil suivi une fois qui construit | construits d'emblée |
| premier flanc seul coupé à ε, 0,1 à 300 `tol` (`narrow_face_of_the_first_side`) | construit, ou refus sans parler du milieu dont le conseil construit | construits d'emblée |
| `kept_within` sur un solide fabriqué (`kept_within_on_a_solid_made`) | congé fusionné du dessus oblique : 0 tel quel ; incliné de 10⁻⁴, vu ; sommet déplacé de 10⁻⁴, vu ; sommet NaN, vu ; coin lointain déplacé, non compté | vérifiés |
| aube G1 coupée à v = 0,7 (`tangent_blade_cut_at_0_7`) | refus « no ball », conseil `unify_faces` suivi, construit | vérifié |
| lentille sphérique retournée (`no_face_without_area`, `no_face_without_area_rounded_scaled`) : mur en L à coude décalé de 0,1, `tol` 10⁻⁷ ; à bout arrondi, échelle 10³, options par défaut | refus « lune », modèle inchangé ; congé des arêtes du milieu à 0,45 de la demi-largeur, comme conseillé : valide, sans lentille ; à `tol` 10⁻⁶ : 14 faces, aucune sphère, G1 | vérifiés ; échouent sur dce1e51 |
| pli sur toute une arête (`fold_refused`) : le congé fusionné du dessus oblique retourné | vu (sinus 1) | vérifié ; échoue sans le tri sur le sinus brut |
| lune plus étroite que `tol` (`no_lune_narrower_than_tol`) : mur en L à coude décalé de 0,01 et 0,1, `tol` 10⁻⁷ | construit sans face plus étroite que `tol`, ou refus « lune », modèle inchangé | vérifié ; échoue sur 3581403 |
| conseil qui abaisse `tol` (`advice_lowering_tol_builds`) : flancs coupés à 2 `tol`, `tol` 10⁻⁷ | « lower tol under … », suivi une fois : construit | vérifié ; échoue sur 3581403 |
| une face par ensemble (`tests_brep_full_round`, 69 cas) | inchangé, une attente de refus mise à jour | 69/69 |
| arrêt (`tests_brep_stop.blends`) | le mur en L : arrêt avant, à chaque point, rappel qui lève, puis succès ; modèle intact | 8 points d'arrêt |
| OCCT (`tests_brep2_occt.full_round_face_sets`) | le mur abaissé aux centres fusionné avec le tube (deux cylindres et un quart de tore) ; volume relu par OCCT à 10⁻⁸ en relatif, validité | vérifié |
| Python (`test_fillet_full_round_face_sets`) | le scénario : 12 faces, un tore, le volume ; le refus d'un côté partiel, ses faces, sa raison `partial_chain` ; `full_round_geometry` qui renvoie à `fillet_full_round` | vérifié |
| galerie (`full_round_l_wall`, via `test_examples.test_fillets`) | le mur en L à bout arrondi : valide, maillage fermé, volume à 10⁻⁶ en relatif | vérifié |

**Comptes** (build Release, env `dev-3.13`, OCCT activé, après les correctifs des § 10 à 10 quinquies) :
- ctest `-j8` : **1152/1152**, dont les 4 tests « fast math », les 23 tests `doc_` et
  `gbs-occt_tests`. La première version de cette note disait « 8 fast math, 44 doc_ » : elle
  comptait deux lignes par test dans le journal de ctest ;
- `tests_brep_full_round_sets` : 39 cas ; `tests_brep_full_round` : 69 cas ;
- pytest (`python -s -m pytest` sur `python/tests`, le module copié hors du dépôt) : **241 passés**.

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
  que la boule) est refusé, pas englouti ;
- (garanti et contrôlé sur chaque résultat du chemin des ensembles, sur ce que l'opération a fait :
  `kept_within`) les bouts d'arêtes à 3 `tol` au plus des sommets des faces faites, plus
  `approx_tol` là où un congé est une peau ; ces faces tangentes à `angular_tol` près là où elles
  rencontrent une face presque tangente (congés entre eux, congé et côté, sphère). Les entités
  données loin des congés ne sont pas contrôlées. Le chemin à une face par ensemble n'a pas ce
  contrôle (inchangé). Le plus grand écart mesuré sur les balayages est de 12 `tol` (échelle 10³,
  peaux à `approx_tol` = 10 `tol`), 2,4 `tol` sur les surfaces exactes.

## 8. Estimation

| Partie | Prévu (h) | Passé (h, environ) |
|---|---|---|
| `setup` à ensembles, ensemble incomplet, extraction de `end_faces` | 3 | 2,5 |
| morceaux : marche sur une plage, coupe, côtés vus le long d'une autre arête | 3 à 4 | 3 |
| copie réduite, des deux côtés | 4 | 2,5 |
| chaîne de congés, fusion des primitives | 2 à 3 | 1 |
| tests C++, Python, OCCT, galerie, note, News | 4 | 4 |
| **Total** | **16 à 18** | **≈ 13** |

## 9. Points validés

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

**Points nouveaux, validés le 1ᵉʳ déc. 2026** : chaque recommandation est retenue telle quelle
(le point 14, `BuildError::roles`, dans une PR à part ; le point 18, avec les deux corrections
reportées). Le texte garde la recommandation, puis la question posée :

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
14. **Savoir quel ensemble reçoit quelle face sans lire le message** (rapport d'usage, point 4).
    Aujourd'hui, `shapes` donne les faces à ajouter dans l'ordre faces1, milieu, faces2. Le
    message a une forme stable (« add to faces1 …; and to middle …; and to faces2 … »), testée en
    C++ et en Python. Mais pour séparer les faces des trois ensembles, il faut encore lire le texte.
    La plus petite addition serait un champ de `BuildError` (et de `BRepError`) : `roles`, un entier
    par entrée de `shapes`, rempli seulement par ce refus (0 pour faces1, 1 pour le milieu, 2 pour
    faces2), vide ailleurs. C'est un ajout public non cassant, mais un nouveau champ de l'API
    d'erreur, commun à toutes les opérations. *Recommandé : oui, dans une PR à part avec la v0.8
    ou plus tard*, avec son pendant Python. *Ajouter `BuildError::roles` ?* Sinon, la forme du
    message reste le contrat.
15. **`PartialChain` pour l'ensemble incomplet** (rapport d'usage, point 6). C'est la seule raison
    que donne `fillet_full_round` ; les autres restent `Unspecified`, comme décidé à la PR 3 (les
    raisons des congés d'arêtes parlent d'un rayon qu'il n'a pas). Aucune nouvelle valeur
    d'énumération. *Recommandé : oui.* *Garder `PartialChain` pour ce refus et `Unspecified`
    ailleurs ?*
16. **Cassures de deux ensembles entre `tol` et 200 `tol` l'une de l'autre** (§ 2.1, relectures).
    Deux cassures à `tol` ou moins l'une de l'autre forment un seul endroit (`holds` : 10 `tol` du
    support, `tol` hors de la face, le seuil d'avant la seconde relecture). Au-delà, elles sont
    construites si le résultat tient les tolérances, contrôlées sur ce que l'opération a fait
    (`kept_within`, § 10 ter). Sinon, refusées en nommant les faces, avec l'un de ces conseils :
    - abaisser `tol` au chiffre donné, et `approx_tol` là où les congés sont des peaux ;
    - fondre une face étroite (`unify_faces`) ;
    - déplacer les cassures à 200 `tol` l'une de l'autre, quand aucun `tol` plus bas ne les sépare.

    Bande refusée d'emblée (nervure et mur en L, échelles 10⁻³, 1 et 10³, `tol` de 10⁻⁷ à 10⁻⁵ de
    la taille) :
    - flancs coupés droits : de 1,5 à 100 `tol` environ (construit à 1 `tol` et moins, et dès
      120 `tol`) ; flanc coupé en biais à travers le contact : jusqu'à 101 `tol` ;
    - face étroite, arête courte du guide : jusqu'à 100 `tol`, conseil `unify_faces` ;
    - coude courbe du mur en L : de 2 ou 2,5 à 100 `tol` environ ;
    - aux options par défaut, à l'échelle 10⁻³ : refusé dès 0,5 `tol` ; à l'échelle 10³ : le mur en
      L refusé « not settled » de 1 à 1 000 `tol`, comme avant cette PR.

    Le conseil, suivi une fois, construit, sauf dans les cas mesurés que liste `limits.md` (des refus
    propres, modèle inchangé) : surtout à l'échelle 10⁻³ avec `tol` 10⁻⁹ ou 10⁻¹⁰, et aux options
    par défaut à cette échelle. Déplacer les cassures de 200 `tol` y construit (150 `tol` est
    construit partout où cela a été essayé). Aucun garde ne retient ce qui a déjà été tenté : un
    refus ne connaît pas les appels précédents.

    Construire sans refus dans cette bande demanderait de changer `cut_face` et `put_on_boundary`
    de `blend.h`, donc les congés d'arêtes du palier 4, qui refusent la même chaîne. Il faudrait
    accepter deux joints à moins de 100 `tol` d'une même arête, sans les recoller. Coût estimé :
    6 à 10 h, avec la reprise des tests du palier 4. *Recommandé : garder ces refus dans cette PR.*
    *Accepter ?*
17. **Écart des bouts d'arêtes admis : 3 `tol`, plus `approx_tol` sur les peaux** (§ 10 ter,
    constat 2). Deux cassures à `tol` l'une de l'autre, chacune trouvée à `tol` près, laissent des
    contacts jusqu'à 1,2 fois cet écart : 2,4 `tol` à 2 `tol`. Les sommets sont élargis d'autant, et
    `check` passe. Sur une peau, ses contacts sont à `approx_tol` des contacts exacts : avec les
    options par défaut (`approx_tol` = 10 `tol`), l'écart admis est donc 13 `tol`, comme ce que
    4721112 et a472043 construisaient. *Recommandé : oui.* L'autre voie, 2 `tol` partout, refuse le
    mur en L à l'échelle 10³ aux options par défaut, qui construisait avant. *Admettre 3 `tol`
    (plus `approx_tol` sur les peaux) ?*
18. **Lunes de la boule posées par `blend.h` entre deux morceaux** (§ 10 quater à 10 sexies). Quand
    deux sections voisines diffèrent de plus de 10 `tol` + `approx_tol`, `blend` (palier 5) pose une
    lune entre elles, parfois retournée, toujours étroite. Un solide qui en porte une, si étroite
    soit-elle (mesuré de 4,6·10⁻⁸ à 2,07 `tol`), passe `check` mais n'est ni maillé ni relu en STEP.
    La PR 7 retire toute lune de moins de 10 `tol` de large si le retrait tient l'écart admis du
    contrôle (point 17) et la G1 à `angular_tol` ; sinon elle refuse, avec le conseil du congé des
    arêtes (sans conseil qui construise à l'échelle 10⁻³, `limits.md`). Coût du retrait, mesuré sur
    le balayage du mur en L : ligne brisée de 1 433 à 23 317 pôles (médiane 2 137), fichiers STEP
    jusqu'à 4,9 Mo, temps médian 135 ms contre 67 ms sans lune ; le raffinement à `tol`/4 est
    gardé. *Recommandé : oui, et corriger dans une PR à part la pose de la lune dans `blend.h`
    (joindre directement deux sections aussi proches) et `check` (refuser une face d'aire nulle).*
    *Accepter ces retraits et ces refus dans la PR 7, et reporter les deux corrections ?*

## 10. Relecture de f2eae9a et rapport d'usage de la documentation

Chaque test ci-dessous échoue sur 4721112 (la tête relue, plus la documentation). Les échecs ont
été relevés avant les correctifs, sur les mêmes tests.

| Constat | Cause | Correctif | Test (échec avant) |
|---|---|---|---|
| **1** cassures presque alignées refusées (10 à 100 `tol`) par un message interne | `cut_face` et `put_on_boundary` de `blend.h` posent un sommet de contact à moins de 100 `tol` d'une arête sur cette arête, et refusent deux tels points ; `pieces_of` faisait des morceaux de cette longueur | première passe : morceaux rendus à leurs voisins (retiré à la seconde, § 10 bis) ; maintenant refus nommant les faces, conseil d'abaisser `tol` ou `unify_faces` ; une arête du guide de 100 `tol` ou moins refusée, conseil `unify_faces` (point 16) | `breaks_nearly_aligned` (« a contact ends at a vertex of a face »), `breaks_nearly_aligned_on_the_guide` (message interne, faces non nommées) |
| **2** la bissection s'arrêtait à la tolérance de l'arête franchie (sommet à 10⁻⁶, volume à 6·10⁻⁸, refus à tol = 10⁻⁸) | `classify` tolère la tolérance de l'arête la plus proche, 10⁻⁶ pour celle d'une coupe | bissection sur le côté signé du contact par rapport à la courbe de l'arête (`inward`) | `crossing_found_precisely` (écart au volume, sommet hors de la coupe, refus à 10⁻⁸) |
| **3** arêtes de contact non rejointes après la fusion | `join_edges` exige la même courbe | `join_smooth_edges` après lui, restreint aux sommets de la fusion (`only`, ajout non cassant dans `unify.h`) | `contacts_joined_when_merged` (12 sommets et 16 arêtes contre 8 et 12) |
| **4** aube à bande étroite : « Surface V eval … out of bounds » | `geometry` évaluait la face du milieu hors de ses bornes pour estimer la largeur | l'estimation ramenée dans les bornes de la surface | `blade_narrow_band` (exception en refus, sans conseil) |
| **5** bout presque tangent avec des ensembles : le conseil de la PR 6 perdu | le chemin des ensembles ne passait pas par l'enrichissement du refus | l'enrichissement extrait (`nearly_tangent_end`), appliqué aux bouts de la chaîne avec la mesure de leur morceau | `nearly_tangent_end` (« end curve … cannot be approximated », sans conseil) |
| **6** la bande sans contact : la mauvaise face nommée, conseil discutable | le refus nommait la première face de l'ensemble | la face en cause nommée, conseil `unify_faces` (puis congéer les arêtes) | `band_without_contact` (face non nommée) |
| **7** face d'un ensemble tenant un contact sans atteindre le milieu : message interne | `reduce` ne la raccordait pas, `blend` refusait ensuite | refus explicite dans `reduce`, la face nommée, conseil `unify_faces` | `face_off_the_middle_holding_a_contact` (« a contact ends inside a face ») |
| **8** une face donnée deux fois change de chemin | l'aiguillage regardait les tailles brutes | aiguillage sur les faces distinctes | `face_given_twice` (le bord du disque refusé) |
| **9** côté donné en partie loin du milieu : refus sans les faces à ajouter | `missing_faces` ne voit que les voisines du milieu | le refus « runs off its face » nomme les faces jointes en tangence au côté et dit de les ajouter (`runs_off`) ; § 2.4 dit exactement ce que couvre `missing_faces` | `band_without_contact`, la bande seule (refus sans faces à ajouter) |
| **10** qualité | — | `check_given` commun à `setup` et `chain_setup` ; `across_other` sur un `std::span` ; `fillet_edges_instead` constante ordinaire ; `width` calculée une fois ; `same_geometry_options` partagée par les deux chemins ; le compte des tests « fast math » corrigé (§ 6 : 4, et non 8 : chaque test apparaît deux fois dans le journal de ctest ; de même 23 tests `doc_`, et non 44) | les tests existants |
| U1 `full_round_geometry` conseillait d'ajouter des faces à des listes qu'il ne prend pas | le refus était celui de `fillet_full_round` | message propre : donner les ensembles à `fillet_full_round`, faces nommées | `geometry_of_one_face_each` |
| U2 bout arrondi mis dans un ensemble : « narrowing to a point », le milieu nommé | rien ne détectait le cas | face d'un côté tangente aux deux côtés, ses normales opposées : refus qui la nomme, « leave it out » | `rounded_end_in_a_set` |
| U3 même ensemble des deux côtés : message de l'aube d'une face | un seul message pour les deux cas | message propre quand les deux listes sont les mêmes | `same_set_on_both_sides` |
| U4 savoir quel ensemble reçoit quelle face | `shapes` est plat | ordre de `shapes` et forme du message stables et testés ; champ `roles` proposé (point 14) | `test_fillet_full_round_face_sets` (Python), `incomplete_sets` |
| U5 deux refus successifs sur la paroi en stade | la boucle n'était vue qu'après l'ajout | la boucle testée sur les ensembles complétés, dite au premier refus | `loop_said_at_once` |
| U6 raison `unspecified` partout | `without_reason` sur tout `fillet_full_round` | `PartialChain` gardée pour l'ensemble incomplet (point 15) | `reasons` |

Aucun constat n'est laissé ouvert. Le point 16 décrit ce qui reste refusé du constat 1, et pourquoi.

### 10 bis. Seconde relecture (a472043)

Chaque test ci-dessous échoue sur a472043. Les échecs ont été relevés avant les correctifs, sur
les mêmes tests.

| Constat | Cause | Correctif | Test (échec avant) |
|---|---|---|---|
| **1** aube à bord d'attaque G1 en carreaux refusée comme bout arrondi | la détection d'U2 prenait toute face d'un côté tangente aux deux côtés, normales opposées, sans regarder le milieu | seules comptent les arêtes tangentes qui touchent une face du milieu (celles d'une face de bout) | `blade_with_a_tangent_leading_edge` (refus « leave it out ») ; `rounded_end_in_a_set` toujours refusé |
| **2** G1 perdue sans refus par la fusion des cassures proches (jusqu'à 7·10⁻⁵, conseil compris) ; cas préexistant à `tol` = 10⁻⁵ | la face cédée remplacée sur ε par le support du voisin : normales décalées de ε/R ; `put_on_boundary` recolle de même à moins de 100 `tol` | fusion retirée ; contrôle de chaque résultat (angle aux arêtes congé-congé, écart des bouts d'arêtes à 2 `tol`), refus sinon, conseil d'abaisser `tol` (et `approx_tol`), vérifié ; `holds` à `tol` / 10 du bord, pour que les cassures au-delà de `tol` soient vues | `curved_breaks_near_one_another`, `breaks_near_one_another` (mesure de l'angle et de l'écart) |
| **3** face étroite d'un ensemble refusée (régression) | la fusion lui retirait son morceau | fusion retirée ; une face étroite garde son morceau. Dans la bande où les congés ne se joignent pas, refus nommant la face, conseil `unify_faces`, vérifié. Mesuré sur la pièce de la relecture (k = 1000, `tol` 10⁻³, entités à 10⁻⁶) : construite, comme sur 4721112 | `breaks_near_one_another` (type 2) |
| **4** cassures courbes ou `tol`/taille ≥ 10⁻⁵ : messages internes, conseil qui ne marche pas | le conseil n'était ajouté qu'à « a contact ends » ; « raise tol » rapprochait les cassures | tout refus des congés de la chaîne réécrit avec le conseil (abaisser `tol`, ou `unify_faces`), qui marche (balayages) ; note, guide et `limits.md` donnent la bande mesurée | `curved_breaks_near_one_another` (k = 1, `tol` 10⁻⁵ : « do not bound a band ») |
| **5** tolérance des sommets : la note disait la moitié de l'écart | — | l'écart géométrique est contrôlé (2 `tol`) et testé ; la note le dit (§ 7) | balayages (écart mesuré) |
| **6** forme du message : « and » contre « , » | deux formes dans le code | une seule : « add to faces1 FaceId(i), FaceId(j); and to middle …; and to faces2 … », comme la docstring et le guide | `incomplete_sets`, exemple du guide |
| **7** bosse courbe : message générique | le refus « not settled » ne nommait pas les faces | il nomme les faces des côtés qui ont changé au dernier tour et conseille `unify_faces`, vérifié | `face_off_the_middle_curved` |
| **8** refus préexistants non documentés | — | aube coupée près du bout : le refus « runs off » conseille `unify_faces` quand le côté est en plusieurs faces, vérifié ; les deux dans `limits.md` | `blade_cut_near_its_tip` |
| **9** tests manquants | — | cassure courbe, face étroite, écart des sommets, volume de `blade_narrow_band` | ceux ci-dessus ; `blade_narrow_band` vérifie le volume de l'aube entière à 2·10⁻⁸ |

Rien n'est laissé ouvert. Le point 16 dit ce qui reste refusé, et ce que coûterait la construction.

### 10 ter. Troisième relecture (380df84)

Les tests ci-dessous sont recompilés contre l'en-tête de 380df84, et contre l'en-tête de cette
révision avec un correctif neutralisé à la fois. Chacun échoue sans son correctif :

| Neutralisé | Tests en échec |
|---|---|
| tout (380df84) | `input_entities_off_far_from_the_fillets`, `scale_1e3_at_the_default_options`, `breaks_within_tol_one_place`, `check_refuses_what_it_should`, `narrow_face_of_the_first_side`, `tangent_blade_cut_at_0_7` (6 sur 33) |
| le contrôle | `check_refuses_what_it_should`, `curved_breaks_near_one_another` |
| `holds` à `tol`/10 | `breaks_within_tol_one_place`, `check_refuses_what_it_should` |
| garde du NaN | `kept_within_on_a_solid_made` |

| Constat | Cause | Correctif | Test (échec avant) |
|---|---|---|---|
| **1** solide valide refusé pour un sommet d'entrée loin du congé, conseil qui boucle | l'écart des bouts d'arêtes était mesuré sur tout le solide | `kept_within` : l'écart n'est mesuré qu'aux sommets des faces faites (congés, sphères, congés fusionnés) | `input_entities_off_far_from_the_fillets` (écart 3·10⁻⁷ à 3·10⁻⁵, tolérance 10 fois) |
| **2** conseils qui ne convergent pas ; échelle 10³ aux options par défaut refusée | seuil de 2 `tol` plus serré que `approx_tol` ; conseil toujours `tol`/10 ; `unify_faces` conseillé où il ne fond rien | écart admis 3 `tol`, plus `approx_tol` sur les peaux (point 17) ; `tol` abaissé jusqu'à l'écart / 300 (les cassures à 200 `tol` au moins) ; `approx_tol` nommé avec `tol` quand il est plus grand que le chiffre ; morceau plus court que `tol` : conseil de déplacer les cassures, sans chiffre ; « not settled » ne conseille `unify_faces` que s'il fond des faces des côtés (essayé sur une copie, `unify_merges`), sinon le congé des arêtes | `scale_1e3_at_the_default_options`, `check_refuses_what_it_should` (conseil suivi une fois, construit), `curved_breaks_near_one_another` et `breaks_near_one_another` (conseil suivi, construit) ; exceptions mesurées au point 16 |
| **3** cassures à 1 `tol` refusées (régression) | `holds` passé à `tol`/10 | `holds` revenu à 10 `tol` / `tol` ; le contrôle garde la sûreté | `breaks_within_tol_one_place` ; bande remesurée (point 16), guide et `limits.md` corrigés |
| **4** contrôle G1 incomplet | les faces contrôlées étaient prises sur les surfaces des congés, avant la fusion ; ni sphères ni arêtes congé-côté | `fresh` : congés et sphères des bouts arrondis, mis à jour par `merge_primitives` ; toute arête d'une telle face dont les deux faces sont presque tangentes en son milieu (sinus < 10⁻²) est contrôlée sur 9 points, congé-côté compris | `kept_within_on_a_solid_made` (congé fusionné du dessus oblique incliné de 10⁻⁴ : vu) |
| **5** aucun test ne prouvait le contrôle ni `holds` | — | tests ci-dessus ; le contrôle refuse le mur en L à `tol` 10⁻⁵, coude décalé de 10 `tol` (G1 à 7·10⁻⁵ sinon) | `check_refuses_what_it_should` (échoue sans le contrôle et avec `holds` à `tol`/10) |
| **6** pli et NaN acceptés | `std::max` avale un NaN ; le sinus d'un pli est nul | sinus compté 1 si les normales s'opposent ou s'il n'est pas un nombre ; écart non numérique compté infini ; refus sur `!(x <= seuil)`. Correction (quatrième relecture) : le tri « presque tangent au milieu » employait ce même sinus, de sorte qu'une arête pliée sur toute sa longueur passait pour vive : le pli n'était **pas** vu ; corrigé au § 10 quater | `kept_within_on_a_solid_made` (sommet NaN seulement) |
| **7** face étroite du premier flanc : message parlant du milieu | le refus des arêtes courtes du guide ne regardait pas si le milieu était coupé | refus seulement si deux faces du milieu touchent l'arête courte ; sinon arrondi comme un autre morceau, contrôlé | `narrow_face_of_the_first_side` (0,1 à 300 `tol` : construits) |
| **8** aube G1 coupée à v = 0,7 refusée sans conseil vérifié | aucune boule près de la cassure (préexistant) | le refus ajoute `unify_faces` quand il fond des faces des ensembles ; suivi, construit ; ligne dans `limits.md` | `tangent_blade_cut_at_0_7` |
| **9** documentation | — | News, docstring, guide, architecture : le contrôle porte sur le chemin des ensembles et sur ce que l'opération a fait ; bande réelle ; « une place » à `tol` | relu |

Aucun constat n'est laissé ouvert. Les sept cas où le conseil doit être suivi deux fois, ou les
cassures déplacées, sont listés au point 16 et dans `limits.md`.

### 10 quater. Quatrième relecture (dce1e51)

**Constat 1 (majeur) : faces sphériques d'aire nulle, retournées, dans des solides rendus.**

- **Pourquoi une sphère apparaît.** Les congés d'une chaîne se joignent par `blend_detail::blend`
  (palier 4). Quand les sections de deux morceaux voisins diffèrent de plus que `blend` n'admet
  (10 `tol` + `approx_tol` pour une peau), et que les congés sont à rayon variable (c'est le cas du
  tritangent), `blend` pose une **lune de la boule** (palier 5, `lune_face`) entre les deux arcs.
  Sur le mur en L à coude décalé, la section d'une peau (le segment droit dans ses paramètres)
  diffère de l'arc du cylindre voisin de 1,1·10⁻⁵ à 2·10⁻⁵ : la lune est posée à `tol` = 10⁻⁷,
  pas à 10⁻⁶. Cette lune sort **retournée** : ses normales s'opposent à celles de ses voisines, ses
  deux arcs sont confondus, son aire est nulle.
- **Ce qui a été essayé.** Retirer la lune et fondre ses deux arêtes (pcurve reparamétrée). Le
  contrôle, mesuré alors sur 65 points, voit un écart de G1 de 1,87·10⁻⁴ entre les deux morceaux,
  à toutes les échelles. La lune cachait donc une vraie cassure de tangence. Le retrait a été
  abandonné. Le même retrait, appliqué aux lunes non retournées (celles que `blend` pose dans le
  bon sens), révèle la même cassure sur 66 constructions de plus : ces lunes-là sont de vrais
  raccords G1 et sont gardées.
- **Correctif retenu**, dans `full_round.h` seulement (`blend.h` n'est pas touché) :
  - le tri de `kept_within` se fait sur le sinus brut, normales opposées comprises : une arête
    pliée sur toute sa longueur est contrôlée et comptée 1 ;
  - `lens_of` repère une face faite bordée de deux arêtes seulement, aux mêmes sommets et à `tol`
    l'une de l'autre ; elle est comptée quand elle est retournée contre une voisine ;
  - les lunes posées par `blend` sont ajoutées aux faces faites (`fresh`) ;
  - une lune retournée est refusée par un message propre : « the blends of two pieces meet across
    a lune of their ball turned back, a face of no area (…; not handled): fillet the edges of the
    middle with the sides instead, at a radius under half its width ». Le conseil est vérifié (le
    congé des arêtes construit, valide, sans lentille).
- **Ce qui reste.** Ne pas créer la lune retournée demande de changer `blend.h` (le sens de la lune,
  ou le choix entre lune et pli). C'est hors de cette PR : point 18.
- **`check`** accepte une face bordée de deux arêtes confondues, d'aire nulle et retournée. C'est un
  défaut de `check`, à traiter à part ; il n'est pas corrigé ici.

**Constat 3 : conseils.** (Remplacé au § 10 quinquies : le seuil à 10⁻⁹ de la taille coupait des
conseils qui construisaient ; il est retiré.) Les cas mesurés où le conseil,
suivi une fois, est refusé de nouveau sont dans `limits.md` ; ce sont tous des refus propres, modèle
inchangé.

**Constat 5 : `unify_merges`** copie tout le modèle. Copier le solide seul le ferait dans le modèle
de l'appelant (`ShapeCopier`), qu'il faudrait ensuite effacer : la copie entière est gardée, sur le
chemin d'un refus seulement, après un point d'arrêt coopératif.

| Constat | Cause | Correctif | Test (échec avant) |
|---|---|---|---|
| **1** lentilles sphériques retournées | lune de `blend` posée retournée ; tri de `kept_within` sur le sinus « plié = 1 » | tri sur le sinus brut ; lentille retournée comptée ; lunes dans `fresh` ; refus propre, conseil du congé des arêtes vérifié | `no_face_without_area`, `no_face_without_area_rounded_scaled` (échouent sur dce1e51) ; `fold_refused` (échoue sans le tri brut) |
| **3** conseils qui bouclent | `tol` abaissé sous ce que la géométrie atteint | (retiré au § 10 quinquies) | — |
| **4** bande écrite | — | `limits.md` et guide : bornes prudentes, cas mesurés | relu |
| **5** copie du modèle | — | point d'arrêt ; choix dit ici | arrêt coopératif inchangé |

Rejoué : les 216 constructions du mur en L de la relecture (`-pr07d-lwall2.cpp`). Aucune lentille ; les constructions qui en portaient sont refusées (« lune » ; 32 d'après la vérification de 3581403, et non 33). Le § 10 quinquies remplace ces comptes.

Point 18 (validé) : **corriger la lune retournée dans `blend.h`** (palier 5), dans une PR à
part. *Recommandé : oui.* En attendant, le mur en L à coude décalé à `tol` = 10⁻⁷, et le mur à bout
arrondi à l'échelle 10³ aux options par défaut, sont refusés avec le conseil du congé des arêtes.
Ils étaient rendus avec une face d'aire nulle. *Accepter ce refus dans la PR 7 ?*

### 10 quinquies. Vérification de 3581403

| Constat | Cause | Correctif | Test (échec avant) |
|---|---|---|---|
| **1** régression du conseil : « lower tol under … », qui construisait, remplacé par « move the breaks » (66 constructions perdues) | seuil absolu `x < 1e-9 × taille` | seuil retiré ; seul reste le cas d'un morceau plus court que `tol` (cassures trouvées séparées là où elles sont un seul endroit), comme sur dce1e51 | `advice_lowering_tol_builds` (échoue sur 3581403) |
| **2** lunes d'aire nulle dans le bon sens laissées dans des solides rendus | `kept_within` ne comptait que les lunes retournées | `drop_lunes` : une lune de deux arcs à moins de `tol` l'un de l'autre, dont les voisines sont tangentes de part et d'autre à `angular_tol` près, normales dans le même sens, est retirée ; sa seconde arête est remplacée par la première dans la face voisine (pcourbe en ligne brisée par 1 025 projections, à 2 `tol` de l'arête entre elles). `narrow_of` : toute autre face faite plus étroite que `tol` (lune à deux ou trois arêtes, retournée, ou dont les voisines ne se joignent pas) est refusée (« lune ») | `no_lune_narrower_than_tol` (échoue sur 3581403) ; `no_face_without_area` (la lune retirée : 14 faces, G1 4,1·10⁻⁶) ; balayage `curved_breaks_near_one_another` : aucune face plus étroite que `tol` |
| **3** conseil de la lune à l'échelle 10⁻³ | le congé des arêtes y est refusé par `fillet` | dit dans `limits.md` : pas de conseil qui construit à cette échelle avec ces tolérances ; donner la pièce à une échelle voisine de 1, ou `tol` 10⁻⁶ de la taille | non vérifié par un test |
| **4** message « lune » pour un pli ou un NaN sans lentille | condition `turn ≥ 0,5` | le message « lune » ne part que si une face étroite est comptée | relu, sans test dédié |

**Retrait des lunes étroites.** Une première version interpolait la pcourbe par une cubique sur
33 points : elle s'écartait de l'arête de 4·10⁻⁵ entre les points, le paramètre de l'arête le long
d'une peau ayant des cassures là où ses segments rationnels se joignent. La version retenue est une
ligne brisée dans les paramètres de la face voisine, par 1 025 projections de l'arête (le point de
départ de chaque projection : le plus proche de 65 points de l'ancienne pcourbe). Elle est
vérifiée entre les points (à 2 `tol` de l'arête : l'arête est déjà à la largeur de la lune de
cette face).

Balayages de la relecture rejoués contre cette révision, comparés à dce1e51 (constructions finales,
d'emblée ou après le conseil suivi une fois) :

| Balayage | Cas | Construits sur dce1e51 | Construits ici | Perdus | Cause des pertes |
|---|---|---|---|---|---|
| nervure (`-pr07d-ribs2.cpp`) | 1 224 | 1 185 | 1 185 | 0 | — |
| mur en L (`-pr07d-lwall2.cpp`) | 216 | 192 | 178 | 14 | refus « lune » : la ligne brisée à 1 025 points ne tenait pas l'écart quand `tol` descend à 3·10⁻⁸ de la taille (corrigé au § 10 sexies ; les voisines se joignaient en G1, à 2,7·10⁻⁷ au plus) |

Sur le mur en L, aucune construction rendue ne porte de lune plus étroite que `tol` ; aucune n'est
invalide ; G1 au plus 10⁻⁵. Ce n'était pas vrai des lunes de 1 à 2 `tol` de large, gardées et
inutilisables (§ 10 sexies).

Point 18 (validé), mis à jour au § 10 sexies.

### 10 sexies. Vérification de 1108561

| Constat | Cause | Correctif | Test (échec avant) |
|---|---|---|---|
| **1** 14 constructions du mur en L perdues par rapport à dce1e51 | la ligne brisée de `drop_lunes` avait 1 025 points fixes : sa flèche (environ 1,2 `tol` à `tol` = 10⁻⁷ de la taille) dépassait le contrôle dès `tol` = 3·10⁻⁸ de la taille. Les voisines se joignaient en G1 (2,7·10⁻⁷ au plus) : la cause écrite au § 10 quinquies était fausse | ligne brisée adaptative : un segment est coupé en deux tant que son milieu est à plus de `tol`/4 de la projection du milieu de l'arête (moins de 2¹⁶ segments, point d'arrêt coopératif à chaque tour) ; l'écart est mesuré aux points, aux milieux et aux quarts des segments, et la tolérance de l'arête le couvre | `no_lune_narrower_than_tol` à `tol` 3·10⁻⁸ (échoue sur 1108561) ; balayage `-pr07d-lwall2.cpp` |
| **2** lune gardée de 1,3 à 1,8 `tol` : `check` passe, maillage et STEP échouent | `narrow_of` ne voyait que les lunes plus étroites que `tol` | `lune_of` : une face faite de deux arêtes entre les mêmes sommets, à moins de `lune_width` = 10 `tol` l'une de l'autre ; retirée si l'écart reste dans ce que le contrôle admet (3 `tol`, + `approx_tol` sur les peaux) et si les voisines sont tangentes à `angular_tol` ; sinon refusée (« lune ») | `no_lune_narrower_than_tol` : 7 constructions (`tol` 10⁻⁷, 10⁻⁸, 3·10⁻⁸ ; coude décalé de 3 `tol` à 0,1), toutes construites sans lune, maillées et relues en STEP à l'échelle 1 (un solide, autant de faces, même volume) |
| **3** `no_lune_narrower_than_tol` acceptait un refus | — | il exige une construction | lui-même |

**Mesure du seuil.** Le retrait neutralisé (en-tête d'essai, hors dépôt), le mur en L à coude décalé
de 2 à 10⁶ `tol`, `tol` 10⁻⁷, 10⁻⁸ et 3·10⁻⁸ de la taille : chaque solide construit qui porte une
lune, de 4,6·10⁻⁸ à 2,07 `tol` de large, échoue à la relecture STEP (et le plus souvent au
maillage) ; les solides sans lune passent les deux. Aucune largeur mesurée n'est donc sûre à
garder. Le seuil de `lune_width` (10 `tol`) couvre toutes les lunes mesurées (2,07 `tol` au plus),
avec une marge.

Le point 18 du § 9 décrit l'état retenu.

**Maillage et STEP, mesurés par la vérification de fea886a.** Les 192 solides du balayage du mur en
L se maillent. L'aller-retour STEP échoue sur 36 d'entre eux, pour deux causes étrangères à cette
PR et déjà présentes avant elle : à l'échelle 10⁻³, l'écrivain STEP écrit une incertitude d'au moins
10⁻⁶ ; à l'échelle 10³ avec `tol` ≥ 1, `StepReadOptions::max_tolerance` vaut 10⁻². Le test
`no_lune_narrower_than_tol` vérifie maillage et STEP à l'échelle 1 seulement. Les deux limites sont
dans `limits.md`.

**Ligne brisée.** Moins de 2¹⁶ segments (le nombre de points est borné à 2¹⁵ avant un tour, et un
tour au plus double les segments) ; seuls les segments nouveaux sont reprojetés à chaque tour, les
résultats identiques (balayage du mur en L rejoué : sorties identiques, hors temps).
