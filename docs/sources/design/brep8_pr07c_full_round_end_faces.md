# Palier 8 — PR 7c : congé tritangent à un bout en plusieurs faces

| | |
|---|---|
| Statut | Cadrage validé le 3 déc. 2026 (§ 8) ; implémentée ; revue de 770735f traitée (§ 10) ; points du § 9 validés le 4 déc. 2026 |
| Périmètre | Un bout de la face du milieu en plusieurs faces : bout arrondi (calotte coupée) et fin libre ; `full_round_sets` jusqu'à un bout arrondi en plusieurs faces ; le congé d'arête dont le contact finit sur un sommet. |
| Dépend de | [brep8_pr06_rounded_end.md](brep8_pr06_rounded_end.md) (`cap_of`, `cap_end`), [brep8_pr07b_full_round_chain_loops.md](brep8_pr07b_full_round_chain_loops.md) (§ 2.7, § 14 points 5 et 7), fins libres du palier 4 (`blend.h`). |
| Hors périmètre | Le bout de tube sur une B-spline fermée, l'autre flanc en faces ; un bout plat aux arêtes arrondies. |

## 1. Objectif

Une nervure importée a souvent un bout en deux quarts de cylindre, un bout plat coupé en deux, un
bout chanfreiné ou en proue. Chacun était refusé, avec le conseil `unify_faces` ou le congé des
arêtes. Ils sont construits, et les faces du bout restent celles du solide donné.

```{image} ../brep/images/fr_ends_in_faces.png
:alt: Une nervure dont un bout est une proue de deux plans et l'autre un demi-cylindre en deux faces, avant et après le congé tritangent
```

## 2. Démarche

**Les faces du bout en ordre.** `end_faces` les range depuis le guide (`Setup::end_faces`).

**Bout arrondi en plusieurs faces.** `round_run` le reconnaît : faces jointes en tangence
(`angular_tol`), normales le long du milieu dirigées vers un seul axe, à `nearly_tangent` près
(constante de la PR 6). Les normales sont lues par les pcurves, pas par projection. `cap_of` garde la
dernière boule et son cercle, le coupe aux arêtes entre les faces et contrôle chaque morceau sur sa
face comme avant (écart, tangence, intérieur). `cap_end` coupe ces arêtes et fait une seule face de
sphère. Un bout d'une face suit le même chemin, avec un morceau.

**Fin libre sur plusieurs faces.** La réduction de M donne au sommet du guide plus de trois arêtes :
`free_end_ring` y coupe le congé par chaque face. Le congé est prolongé aussi loin que vont les
sommets du bout, une proue pouvant être longue.

**Le cas centré.** L'arête entre deux faces d'un bout symétrique touche la boule au contact sur M,
donc là où elle commence. Elle est coupée comme avant la PR partout où le congé la rencontre à
l'intérieur d'elle-même ; là seulement où ce n'est pas le cas, le congé passant à `tol` près de son
départ, elle est gardée entière et le sommet est mis à son départ (`End::kept`).

**Le contact sur l'autre sommet** (`land`, décision 5). Là seulement où la coupe de l'arête voisine
serait refusée (le contact sur son autre sommet, ou au-delà), un contact qui finit à `tol` près de ce
sommet emporte l'arête entière et finit sur lui. Aucun autre congé ne doit finir à ce sommet.

**La garde des faces touchées** (`refuse_touching`). Après la construction, dans chaque face dont un
bout nouveau (atterrissage, arête gardée, calotte ou fin libre en plusieurs faces) a remplacé le
contour, aucune nouvelle arête ne doit passer à `tol` d'une autre arête du contour. Le voisinage d'un
sommet commun est exclu : sur 4 `tol` toujours ; sur 3 `tol` / sin a quand les deux arêtes partent du
même côté (a, l'angle entre elles, sous 90°), et c'est alors le sinus qui est comparé : sous 0,01, refus.
Une nouvelle arête qui ne sort jamais de cette zone (plus courte qu'elle depuis ses sommets) est
refusée aussi. La comparaison se fait sur des polylignes à `tol` / 4, plafonnées à 4096 segments
(au-delà, l'écart n'est plus garanti). Sinon la face resterait sans intérieur ou serait croisée par son
propre bord.

**`full_round_sets`.** `rounded_ends_in_pieces` cherche les suites de faces le long du milieu qui sont
un bout arrondi, avec les conditions de `rounded_end_across` ; chaque côté s'y arrête.

## 3. Ce que le point 5 touche

`split_at` sert aux fins libres, aux calottes et aux onglets. Le changement porte sur les fins
libres (`free_end`, `free_end_ring`) et les calottes ; les onglets, les coins et les booléens ne
l'utilisent pas. Les congés d'arêtes concernés sont ceux refusés par « a contact meets the face at an
end of its edge at a vertex of it » (trois arêtes au sommet) et « …meeting an edge next to it at its
other vertex » (plus de trois).

## 4. Refus

Le modèle est inchangé après chaque refus.

| Refus | Conseil ou raison |
|---|---|
| faces du bout, certaines tangentes à un côté, qui ne sont pas un bout arrondi (bout plat aux arêtes arrondies, bout en D) | inchangé : congé des arêtes, ou `unify_faces` |
| faces d'un bout qui ne coupent pas le congé dans l'ordre | congé des arêtes (ajouté au message) |
| congé d'arête : face de bout plus basse que le rayon de plus de `tol` | débordement, hors périmètre |
| congé d'arête : deux congés au même sommet | inchangé |
| congé d'arête ou tritangent dont une nouvelle arête touche le bord d'une face (contact qui longe un bord en une ou plusieurs arêtes, ou en partie ; face prise entière ; calotte au pied d'une marche) | refus, comme avant la PR (§ 10) |
| bout en éventail : plusieurs arêtes d'un bout partant du même sommet du dessus, au milieu du dessus (là où la boule le touche) ou rencontrées hors d'ordre (face de bout plate en éventail depuis le milieu, bout en pyramide, proue à pointe multiple) | refus « out of turn », avec le congé des arêtes ; l'éventail depuis un sommet décentré est construit (`flat_end_in_a_fan`) |

## 5. Ce qui change pour un appelant

- `BlendCap::pieces` ajouté (`BlendCapPiece` : `face`, `arc`, `on_face`, `deviation`), lié en Python.
  `arc` reste le cercle entier. `face` et `on_face` sont ceux du premier morceau : un appelant qui
  ne lit que `face` ne voit qu'une partie d'un bout en plusieurs faces.
- Des refus deviennent des constructions ; aucun code d'erreur nouveau, aucune signature changée,
  aucune tolérance nouvelle.

## 6. Tests

`tests/tests_brep_full_round_ends.cpp` (échelles 10⁻³, 1 et 10³ ; `check`, maillage fermé, STEP relu) :

- bout arrondi en 2 à 4 faces, à un bout et aux deux, côtés permutés, flancs en 1 et 2 faces : à
  10⁻⁸ de la forme fermée, une sphère par bout ; à dépouille de 2 à 15 degrés, idem ;
- bout plat en 2 (dont au milieu) et en 3, chanfreiné, proue centrée et décentrée (jusqu'à 2 de long
  pour 0,4 de demi-largeur), bout rentrant : à 10⁻⁸ ;
- coupe à 0,1 à 10⁵ `tol` du milieu (`tol` 10⁻⁶ et 10⁻⁷, proue et bout plat) : tout construit, volume
  à `tol` près ;
- `full_round_sets` depuis une face par flanc, puis construction ;
- congé et chanfrein d'arête finissant sur un sommet, balayage de 0,1 à 1000 `tol` : construits, sauf
  la face de bout trop basse de plus de `tol`, refusée ; congé à un sommet de quatre arêtes ; face
  prise entière (bord d'une arête et de plusieurs) et congés qui se rejoignent, toujours refusés ;
- les cas de la revue (§ 10) : construits et maillés fermés, ou refusés proprement.

Quatre tests existants attendaient les refus levés et ont changé : `refusals`, `refusals_of_shape` et
`rounded_end_refusals` (`tests_brep_full_round`), `end_in_several_faces`
(`tests_brep_full_round_chain_loops`).

## 7. Mesures à connaître

- **Volume près du milieu.** L'arête n'est gardée entière que si le congé ne la rencontre pas à
  l'intérieur d'elle-même. Ailleurs, elle est coupée et le bout de moins de `tol` part avec le coin.
  Écart de volume sous `tol` sur tout le balayage.
- **Bout plat en trois faces à bande étroite.** La bande du milieu, centrée, de 0,5 à 30 `tol` : refus
  propre (« a blend meeting several edges at their common vertex… »), modèle inchangé, aux trois échelles ;
  à 1000 `tol`, construit et juste. La base refusait tout. Test : `flat_end_with_a_narrow_strip`.
- **Bande étroite à un bout arrondi.** Un morceau de 10 à 1000 `tol` de large devient un plan à la
  construction du prisme ; il tourne de w / 2r par rapport à ses voisins, plus que `angular_tol` : refus
  propre, modèle inchangé. Le message donne l'`angular_tol` qui en fait un bout arrondi en morceaux
  (deux fois ce tour) ; suivi, construit, volume de la forme close (`narrow_piece_of_a_rounded_end`).
  Il conseillait d'ajouter les quarts du bout aux côtés, puis de congéer les arêtes : deux refus.
- **STEP à l'échelle 10⁻³.** La relecture d'une calotte s'écarte de 4 à 6·10⁻⁶ en volume ; le bout d'une
  face s'écartait déjà de 1,5·10⁻⁵ avant cette PR.

## 8. Décisions du cadrage (validées le 3 déc. 2026)

1. **Calotte, fin libre et `full_round_sets` ici ; le bout de tube sur B-spline fermée à part.** Oui.
2. **Construire les proues que les faces du bout coupent franchement.** Oui ; la pointe reste refusée.
3. **Garder les faces du bout, sans `unify_faces` implicite.** Oui.
4. **Ajouter `pieces` à `BlendCap`.** Oui.
5. **Traiter le contact sur un sommet dans le code commun des congés**, sans branche propre au
   tritangent. Oui (le cadrage recommandait non) ; les congés d'arêtes concernés ont leurs tests.

## 9. Points validés (4 déc. 2026)

1. **Prolonger le congé jusqu'au bout de la proue** (au lieu de refuser au-delà d'environ un rayon) : la
   « proue hors de portée » de la décision 2 est alors construite dans tous les cas essayés.
   *Validé : oui.*
2. **La garde `refuse_touching`** refuse aussi les faces à bande plus étroite que `tol` le long du
   nouveau bord, quand le congé y atterrit sur un sommet. Dans ces cas la base refusait aussi, ou
   construisait sans atterrissage, et rien ne change là. *Validé : oui.*
3. **Laisser refusée la bande étroite du § 7**, sans changer `make_prism` ni relâcher `angular_tol` de
   soi-même : le refus donne l'`angular_tol` qui construit. *Validé : oui.*
4. **Le seuil de sinus 0,01 de `refuse_touching`** (§ 2). C'est une tolérance angulaire nouvelle, fixe,
   qui ne suit pas `angular_tol` : elle décide seule entre construit et refusé quand une nouvelle arête
   part le long d'une arête de la face. La base refusait ces pièces. *Validé : oui, tel quel.*

## 10. Relecture de 770735f

Revue du 3 déc. 2026 : 2 bloquants, 2 importants, 4 mineurs. Règle suivie : jamais un solide faux ;
là où la base refusait proprement et où la PR ne construit pas juste, le refus de la base revient.

| Constat | Cause | Correctif | Test |
|---|---|---|---|
| B1. Congé ou chanfrein qui atterrit sur un sommet puis longe un bord en plusieurs arêtes, ou en partie, ou sort de la face : solide sans intérieur (`check` vrai, maillage ouvert) | la garde comparait trois points à une seule arête | `refuse_touching` sur les faces touchées, après la construction (§ 2) | `edge_blend_landing_along_the_border`, `edge_blends_taking_a_face_whole` (bord en trois arêtes) |
| B2. Bout arrondi posé sur une marche à la hauteur de la boule, une face comprise à 10⁻³ : solide faux | `cap_end` atterrissait sans garde | la même garde, sur les faces du bout | `rounded_end_on_a_step` |
| I1. 78 congés d'arête construits par la base, refusés « out of turn » (arête peu vive, sommet de quatre arêtes ou plus) | l'arête touchée à son départ était cherchée avant la rencontre ordinaire | la rencontre de la base d'abord ; l'arête gardée entière seulement là où elle échoue ; l'atterrissage seulement là où la base refusait | `edge_fillet_at_a_shallow_ridge` |
| I2. `full_round_sets` prenait un virage en U en 2 ou 3 faces pour un bout arrondi | rien ne vérifiait que le bout sépare les deux côtés | le long du bord, un sens doit mener à `faces1`, l'autre à `faces2` ; entre les mêmes faces données, le plus étroit | `sets_past_a_u_turn` |
| M1. Bande plus étroite que `tol` construite ou refusée selon le découpage du bord | idem B1 | la garde ne dépend plus du découpage ; l'atterrissage seulement où la base refusait | `edge_blend_landing_along_the_border` |
| M2. Conseils qui ne construisent pas (bout plus large que la nervure, bandes étroites) | conseils de la base | inchangés, signalés (§ 7) | — |
| M3. Refus de `split_at` sans conseil sur un bout en plusieurs faces | — | conseil ajouté | — |
| M4. Tests trop faibles | — | maillage fermé dans les balayages (`expect_closed`), bord en plusieurs arêtes, l'assertion « several faces at an end » de `refusals` rétablie | — |
| Soupçon 1 : message « unify them first » encore atteignable | — | non atteint dans les pièces essayées ; réécrit (congé des arêtes) | — |
| Soupçon 2 : sommet importé lâche (10⁻⁴) | — | même issue que la base, aucun solide faux (sonde) : ne tient pas | — |

Antérieur à la PR, non corrigé ici : un contact qui sort de sa face entre deux stations, ou qui longe un
bord sans atteindre de sommet, donne un solide faux avec `check` vrai (72 cas de la sonde `dip`,
identiques sur la base) ; écrit dans `limits.md`.

## 11. Relecture de 0c9bf15 et rapport d'usage

Relecture des docs du 4 déc. 2026 (4 mineurs) et rapport d'usage de la documentation (points 1, 2, 5).

| Constat | Correctif | Test |
|---|---|---|
| Usage 1. `full_round_sets` refuse une face seule en Python (TypeError), `full_round_geometry` l'accepte | la liaison prend une face ou une liste pour chaque ensemble ; le tuple rendu est toujours de listes | `test_fillet_full_round_chain_loops` |
| Usage 2. Bout plat aux arêtes arrondies : le conseil « fillet the edges of the middle with the sides », suivi tel quel, est refusé (chaîne en partie) | le conseil dit d'y joindre toute arête jointe en tangence (une chaîne tangente se congée entière) ; dans `fillet_edges_instead`, `split_at`, `free_end_ring` et les refus « no ball » et « balls nest » | `refused_advice_followed` |
| Usage 5. Petit morceau d'un bout arrondi (10 à 1000 `tol`) : aucun conseil ne construit | `turned_end` : là où un tour entre faces au bord du milieu dépasse `angular_tol` (au plus 0,05) et où, à deux fois ce tour, les ensembles complétés tiennent un bout arrondi en morceaux, le refus donne cet `angular_tol` (et ne conseille plus le congé des arêtes) | `narrow_piece_of_a_rounded_end` |
| Mineur 1. « plusieurs arêtes au même sommet ⇒ refus » trop large | guide, News, `limits.md`, § 4 : refus au milieu ou hors d'ordre ; l'éventail décentré construit | `flat_end_in_a_fan` |
| Mineurs 2 et 3. Zone d'exclusion décrite sans condition ; refus d'une arête restée dans la zone non documenté | § 2 et commentaire de `refuse_touching` : la condition réelle, le sinus, le plafond de 4096 segments, ce refus | — |
| Mineur 4. `architecture/fillets.md` en retard sur 4788006 ; bande étroite d'un bout plat non citée | `fillets.md` suit le code ; § 7 et `limits.md` citent le refus de 0,5 à 30 `tol` | `flat_end_with_a_narrow_strip` |

