# Congé au pied d'une aube

Note de conception. Besoin : un congé de rayon constant sur la boucle fermée des arêtes de pied
d'une aube posée sur une surface de révolution (moyeu, et carter quand l'aube le touche). Le solide
est un volume fluide : un secteur entre moyeu et carter, moins l'aube (flancs, bord d'attaque et
bord de fuite en B-spline, cousus). Échelle : envergures de 0,05 à 0,3 m, rayons de 1 à 2 mm.

## 1. Ce qui refuse aujourd'hui

Trois pièces essayées (un stator, le rotor 37 et une troisième pièce) sont refusées à tout rayon,
de 0,03 à 2 mm. Le rayon demandé est pourtant possible sur chacune : aucun rayon de courbure
concave, vu du fluide, n'y est sous 6 mm. Les petits rayons sont ceux des bords d'attaque et de
fuite (0,07 à 3,8 mm), qui sont convexes vus du fluide : la boule ne s'y replie pas. Les écarts de
couture sont sous `tol`. Trois causes, une par PR :

| Cause | Nature | PR |
|---|---|---|
| Le support d'une face (sa surface prolongée, où l'on cherche les contacts) se replie hors de la face. Exemple : le bord d'attaque du rotor 37 sous le moyeu. Le congé était refusé pour une courbure qui n'est pas celle de la face, avec une limite NaN ou sans rapport avec la géométrie. | défaut | 1 |
| Le contact de la boule passe sur la face d'aube voisine, jointe en tangence (stator : bord de fuite de 0,65 mm). Le congé de chaque arête vit sur sa face prolongée, et les boules ne se rejoignent pas au sommet. | fonction manquante | 2 |
| Coin convexe de l'aube : une arête vive non congée entre deux faces d'aube, avec une cassure de 0,1° à 90°. Les congés de deux arêtes de pied voisines divergent au lieu de se couper. | fonction manquante | 3 |

## 2. Les trois PR

1. **Le support sans repli hors de la face** (cette PR). Le support n'est prolongé que là où son
   décalage ne se replie pas ; un repli du prolongement hors de la face ne refuse plus. Un repli sur
   la face refuse, avec la limite de la face.
2. **Le contact sur la face tangente voisine.** Une chaîne d'arêtes de pied dont les faces d'aube
   sont jointes en tangence est congée sur l'ensemble de ces faces, depuis `fillet`. Le stator
   construit ensuite.
3. **La pièce de coin** autour d'une arête vive non congée : l'enveloppe de la boule qui roule
   autour de l'arête en restant sur le moyeu. Le rotor 37 construit ensuite, à 0,1 et 0,2 mm. La
   troisième pièce, dont les arêtes vives penchent, attend la coupe de l'enveloppe selon son
   auto-intersection (§ 9.2, décision 6).
4. **La face plus étroite que la boule** (§ 10) : le bord d'attaque du rotor autour duquel la boule
   roule, où le contact quittait sa face. Repris en second essai, après le refus seulement.

## 3. Décisions validées (4 déc. 2026)

1. Commencer par la PR 1 seule, testée sur le rotor 37. Oui.
2. Le pied se donne toujours par ses arêtes (`fillet`) : aucun appel nouveau, aucune casse d'API.
   Oui.
3. Pas de nouvelle tolérance angulaire : toute cassure au-delà d'`angular_tol` passera par la pièce
   de coin (PR 3). Oui.
4. Un seul critère de tangence pour `fillet` et `fillet_faces`, celui de la détection de chaîne
   (PR 2). Oui. Amendé le 4 décembre 2026 (§ 8.6, point 2) : `fillet_faces` prend ce critère ou
   `angular_tol`, le plus large des deux, pour ne rien refuser de ce qui construisait.
5. La pièce de coin est l'enveloppe exacte de la boule, approchée à `approx_tol` (PR 3). Oui.

## 4. PR 1 : ce qui change

`fillet_detail::unfold_support` (`gbs-brep/fillet.h`) est appelée après `offset_surface`, aux deux
endroits où le congé décale les supports de ses faces (rayon constant, rayon variable). Elle n'agit
que si le décalage se replie sur la boîte du support. Partout où master construisait, rien ne change.

- **La face d'abord.** La boîte du support est réduite à celle de la face
  (`classify_detail::face_uv_box`). Si le décalage s'y replie, la boîte reste celle de la face : le
  refus `Curvature` et sa limite sont ceux de la face, et non plus ceux du prolongement.
- **Puis le prolongement, côté par côté.** Sinon, chacun des quatre côtés de la boîte est rendu au
  prolongement, aussi loin que le décalage ne se replie pas (12 bisections par côté). Les contacts
  ne sont cherchés que dans cette boîte. Un contact qui aurait besoin de la partie repliée sort de
  sa face : refus `TooLarge`, jamais un solide faux.
- **La bande de l'arête gardée.** La boîte de la face doit contenir la bande de l'arête (la boîte de
  sa pcurve, `Support::band`), à 10⁻⁹ de la boîte près (l'arrondi d'une bande posée sur le bord de la
  face). Sinon (une face lue au-delà de la couture d'une surface, sa boîte prise autrement), rien
  n'est coupé : le refus reste celui de master.
- **La limite.** `curvature_limit` donne la limite quand la marge trouvée est au plus
  `offset_fold`, c'est-à-dire quand le pli est trouvé au rayon demandé lui-même : c'est ce rayon,
  refusé (la limite est exclusive, `BuildError::limit`). Elle donnait NaN.

Le rotor 37 : l'arête moyeu / bord d'attaque était refusée `Curvature`, limite NaN. Elle est
maintenant refusée « a contact runs off its face » (`TooLarge`) : la boule de 1 ou 2 mm est plus
large que le bord d'attaque (0,57 mm le long du moyeu). Ce cas relève des PR 2 et 3.

## 5. Tests

`tests/tests_brep_fillet_support.cpp` :

- `leading_edge_continued_below_its_root` lit `tests/in/blade_root_leading_edge.json`. C'est un
  morceau du volume fluide du rotor 37 autour du pied du bord d'attaque : le `common` avec un cube de
  6 mm, les surfaces B-spline réduites par `trimU` / `trimV` à la boîte de leur face élargie de 10 %,
  le modèle compacté (122 ko, 9 faces). Sur master, l'arête moyeu / bord d'attaque est refusée
  `Curvature`, limite NaN ; le test affirme que ce n'est plus le cas et nomme le refus qui vient.
- `top_of_a_truncated_cone` : le bord du haut d'un cône tronqué (rayons 3 et 1, hauteur 2 ; limite
  √2). Son prolongement vers le sommet se repliait : master refusait dès 0,6 avec une limite fausse.
  Il est construit à 0,6, 0,9 et 0,97 √2 : `check`, maillage fermé, volume ôté contre Pappus à
  10⁻⁷ près aux échelles 1 et 10³, et à 10⁻⁴ à l'échelle 10⁻³ (l'erreur de `signed_volume` à cette
  échelle, la même sur master). Il est refusé `Curvature` à 1,03 et 1,1 √2, limite √2 à 2 % près.
- `limit_at_the_radius_asked` : un disque bordé d'un cercle NURBS exact, au rayon 1 − 5·10⁻¹⁰. La
  limite est finie, au plus le rayon demandé, à 10⁻⁶ de 1 ; master donnait NaN.
- `limit_on_a_cylinder_kept`, `limit_on_a_bspline_face_kept` : balayage du rayon autour de la vraie
  limite là où le correctif ne change pas l'issue (le décalage d'un cylindre ne dépend pas de la
  boîte ; le repli de la demi-ellipse est sur la face). On construit à 0,5, 0,9 et 0,97 fois la
  limite ; on refuse `Curvature` à 1,03, 1,1 et 1,5 fois, la limite à 2 % près. Ils passent aussi
  sur master : ils gardent la limite de la face.

## 6. Points validés (PR 1, 4 déc. 2026)

1. **Les contacts cherchés dans le support réduit.** Là où le prolongement se replie, un contact qui
   en aurait besoin est refusé « runs off its face » (`TooLarge`), et non plus `Curvature`.
   *Validé : oui.*
2. **12 bisections par côté.** Le prolongement est rendu à 2⁻¹² près de sa longueur. Ce n'est pas
   une tolérance : la boîte gardée est toujours une boîte où le décalage ne se replie pas, et elle
   contient toujours la boîte de la face dans le support, et la bande de l'arête (sinon rien n'est
   coupé). Les sorties de la relecture sont identiques à 4, 12 et 24 bisections. Ce coût n'existe
   que sur le chemin de refus de master.
   *Validé : oui.*
3. **Le fichier de test de 122 ko** dans `tests/in/` (le plus gros y fait 68 ko). Une pièce de
   substitution faite de zéro (bord d'attaque B-spline étroit, demi-cercle interpolé) ne reproduit
   pas le repli : il vient de la surface du rotor 37 prolongée sous le moyeu. *Validé : oui.*
4. **L'arrondi de 10⁻⁹ de la boîte** dans le test de la bande (§ 4) : ce n'est pas une tolérance de
   géométrie, seulement l'arrondi d'une pcurve posée sur le bord de sa face (le haut du cône).
   *Validé : oui.*

## 7. Relecture de 8787232

Revue du 4 déc. 2026 : 0 bloquant, 1 important, 2 mineurs, 2 soupçons, aucun solide faux.

| Constat | Correctif | Test |
|---|---|---|
| Important : les tests de limite passent sans le correctif ; aucun congé que la PR construit, ni la limite corrigée | le cône tronqué (construit jusqu'à 0,97 √2, volume contre Pappus, trois échelles), la limite au rayon demandé ; les deux tests anciens renommés `_kept` et commentés | `top_of_a_truncated_cone`, `limit_at_the_radius_asked` (échouent sur master) |
| Mineur : la doc de `curvature_limit` disait encore « NaN when it is not below \|d\| » | doc réécrite | — |
| Mineur : la doc de `no_margin` restée au-dessus d'`unfold_support` | remise à sa place | — |
| Soupçon : limite non exclusive de 10⁻⁹ dans la branche nouvelle | la limite est min(\|d\| / (1 − m), \|d\|) : exclusive | `limit_at_the_radius_asked` (limite ≤ rayon demandé) |
| Soupçon : face à travers la couture d'une surface non primitive, `core` sans la face | la boîte de la face doit contenir la bande de l'arête, sinon rien n'est coupé (refus de master). Sondé sur le prisme d'une ellipse B-spline rationnelle fermée : mêmes issues que master | — |
| Non couvert : rayon variable, tore | sondés : le cône à rayon variable (loi linéaire de 0,5–0,7 à 0,9–1,1) est construit, `check` vrai, maillage fermé, là où master refusait avec des limites fausses (0,42 à 0,0028) ; de 0,6–1,2 il reste refusé `Curvature`, limite √2. Le tore coupé à 60° : mêmes issues que master, tout ce qui est construit est valide et fermé | — |


## 8. PR 2 : le contact sur la face tangente voisine (as built)

### 8.1 Ce qui refusait

Le congé de chaque arête de pied vit sur ses deux faces prolongées. Deux congés d'une chaîne se
joignaient à la section passant par leur sommet commun. Les faces d'aube changent pourtant à ce
sommet : flanc d'un côté, bord de fuite de l'autre, jointes en tangence (G1, pas G2) le long de
l'arête d'aube eb.

À cette section, la boule du flanc touche le flanc prolongé au-delà d'eb dès qu'eb sort du plan
de section (aube inclinée ou vrillée). Celle du bord de fuite touche, elle, le bord de fuite
prolongé. Les deux boules s'écartent comme r², faute de G2 : 9,6·10⁻⁵ à 2 mm sur le stator, pour
une limite de 3·10⁻⁵. D'où le refus « blended edges meeting at a vertex but not tangentially ».

### 8.2 La jonction au franchissement (`blend_detail::crossing_joint`)

La boule qui touche eb y touche les deux faces en un même point, avec une même normale (les faces
sont tangentes le long d'eb). Elle appartient donc aux deux congés. Les deux congés se joignent
sur cette boule :
- le contact du premier finit sur eb ;
- celui du second y commence (`put_on_boundary` coupe eb) ;
- le côté commun (le moyeu) est joint comme avant.

Chaque congé est prolongé de 1,5 rayon au-delà du sommet, le long d'une chaîne, ce qui couvre la
jonction déplacée. Sur le stator, elle bouge de 6 µm à 0,4 mm ; sur l'aube inclinée de 0,1, de
0,2 mm sur un flanc à 0,75 mm sur un bout.

Rien n'est déplacé, et la jonction au sommet refuse ou non comme avant, dans ces cas :
- les faces sont les mêmes des deux côtés, ou diffèrent des deux ;
- eb n'est pas une seule arête du sommet entre ces faces, ou bien eb est congée ;
- un franchissement n'est pas trouvé dans le congé prolongé ou dans eb ;
- les contacts à la section du sommet sont déjà à `tol` des franchissements (sinon on couperait
  un éclat d'eb : `full_round_sets.blade_in_patches` bougeait de 10⁻⁹ et son volume s'en
  ressentait) ;
- les faces ne sont pas tangentes au franchissement. Le critère est celui d'une chaîne, sur leurs
  normales : 1 − cos ≤ 10⁻⁶. Une cassure plus forte relève de la pièce de coin (PR 3).

### 8.3 L'arc commun projeté au seuil de la jonction

À la jonction, l'arc d'un congé est reprojeté sur l'autre quand les deux sont le même arc
paramétré autrement. Cette projection se faisait à `tol` / 10. Or les bouts de l'arc, aux contacts
du premier congé, sont à l'écart des contacts près du second (6·10⁻⁷ sur le substitut à 2 mm). Ils
tombent sur les bornes u de sa surface, et la projection y échouait (`BeyondBounds`). Le substitut A
était refusé pour cela, ses deux arcs étant pourtant le même à 2,4·10⁻⁷ près.

La projection est maintenant d'abord tentée à `tol` / 10. En cas d'échec, elle est refaite au
seuil de la jonction elle-même (`limit`, qui existait déjà) : l'arc n'est accepté que dans cette
limite, comme avant.

### 8.4 Le critère de tangence de `fillet_faces`

Les faces d'un côté de `fillet_faces` sont jointes si leurs normales le long de leur arête commune
sont à `angular_tol` l'une de l'autre, comme avant (`smooth`), **ou** vérifient 1 − cos ≤ 10⁻⁶
(`smooth_as_chain`), comme les arêtes d'une chaîne dans `fillet` : le plus large des deux (point 2
du § 8.6, validé). Rien de ce qui construisait sur master n'est refusé. Les ensembles de la pleine
ronde gardent `angular_tol` seul, que leurs refus conseillent (PR 7c) : ils partagent `smooth` et
`sides`, hors périmètre.

Ce qui change, mesuré sur un sol et une paroi de deux plans cassée de e autour d'une arête
verticale, r = 0,05 :

| e (rad) | `angular_tol` | master | PR 2 |
|---|---|---|---|
| 10⁻⁵ | 10⁻⁵, 0,6 | construit | construit |
| 10⁻⁴ | 10⁻⁵ | refusé `InvalidId` « not joined tangentially » | **construit** (le congé de la chaîne, comme `fillet`) |
| 10⁻⁴ | 0,6 | construit | construit |
| 10⁻³ | 10⁻⁵ | refusé `InvalidId` | refusé par `fillet` (« not tangentially ») |
| 5·10⁻³ | 10⁻⁵ | refusé `InvalidId` | refusé `InvalidId` |
| 5·10⁻³ | 10⁻², 0,6 | refusé par `fillet` (onglet) | refusé par `fillet` (onglet) |
| 0,1 ; 0,5 | 10⁻⁵ | refusé `InvalidId` | refusé `InvalidId` |
| 0,1 ; 0,5 | 0,6 | construit (onglet) | construit (onglet), testé |

Le stator : `fillet_faces(moyeu, faces d'aube)` était refusé (raccords à 0,001–0,003°, au-delà
d'`angular_tol`) ; il revient maintenant au `fillet` des arêtes de pied, qui construit.

### 8.5 Mesuré

- **Stator entier** (le fichier), au moyeu, au carter et aux deux : construit à 2, 1 et 0,5 mm,
  avec `check` vrai et le maillage fermé. Master refuse à 2 mm.
- **Morceau du stator** autour du pied du bord de fuite (`tests/in/blade_root_trailing_edge.json`,
  le `common` avec un cube de 10 mm, 114 ko, 9 faces) :
  - master refuse à 2, 1 et 0,5 mm ; la PR construit aux trois, `check` vrai, maillage fermé ;
  - les noms des faces sont gardés ;
  - le STEP est relu avec autant de faces, voir le point 3 du § 8.6 pour le volume.
- **Substitut A** (secteur de 60° d'un anneau de moyeu 0,1 ; aube en stade, bouts de 0,6 mm, G1) à
  2 mm, aux échelles 10⁻³, 1 et 10³ :
  - construit, `check` vrai, maillage fermé ;
  - STEP relu avec 14 faces et le volume à 2,5·10⁻⁷ près ;
  - noms gardés.
  - Volume d'une portion droite : la différence de deux aubes de flancs plus longs de 10 k, contre
    deux fois l'aire exacte du coin (le flanc, le cercle du moyeu, la boule) fois 10 k. Écart de
    6·10⁻⁶ en relatif (1,8·10⁻⁵ à l'échelle 10⁻³) ; 1,8·10⁻⁴ sans le contrôle de normale des
    petits congés (point 1 du § 8.6).
  - Master le refuse à 2 mm à toutes les échelles.
- **Aube inclinée de 0,1** : master refuse à 1 et 2 mm ; la PR construit.
- **Rotor 37 et troisième pièce** (moyeu, carter, les deux ; 2, 1 et 0,5 mm) : mêmes refus que
  master, modèle inchangé, aucun solide faux.
  - Rotor 37 : « a contact runs off its face » (bord d'attaque de 0,57 mm, PR 3).
  - Troisième pièce : « do not meet along a curve across the narrower » (coin de l'aube, PR 3).
- **Tangence** (sinus entre les normales des deux faces, de part et d'autre de chaque arête du
  congé, 21 points ; contrôle de normale à 10 `approx_tol`, point 1 du § 8.6) :

  | Cas | contacts | arcs de jonction |
  |---|---|---|
  | Morceau du stator, 2 / 1 / 0,5 mm | 2,6 / 4,2 / 2,7·10⁻⁶ | 6,0 / 6,0 / 6,1·10⁻⁵ |
  | Substitut, 2 mm, trois échelles | 7·10⁻⁷ | 7·10⁻⁷ |
  | Aube inclinée, 2 / 1 mm | 6·10⁻⁷ / 2·10⁻⁶ (contacts et arcs ensemble) | |

  - Les 6·10⁻⁵ du stator ne viennent ni de la mesure ni du congé : ce sont ceux des faces d'aube
    elles-mêmes, jointes à 5,7·10⁻⁵ (flanc 2 / bord de fuite) et 6,6·10⁻⁵ (flanc 1 / bord de
    fuite) le long de leurs arêtes. Chaque congé est tangent à sa face à 10⁻⁸ près au voisinage de
    la jonction ; deux congés s'y rejoignent donc avec l'angle des faces qu'ils suivent, que le
    critère de chaîne admet (jusqu'à 1,4·10⁻³). Limite connue : la tangence entre deux congés
    d'une chaîne est celle des faces données.
  - Le test borne la tangence des contacts à 10⁻⁵ ; celle des arcs de jonction du stator, au
    pli mesuré de ses faces d'aube plus 10⁻⁵.

### 8.6 Points validés (4 et 5 déc. 2026)

1. **La tangence mesurée, et le contrôle de normale des petits congés.** *Validé le 4 décembre
   2026 : oui, dans la PR 2 en commit séparé.*
   - Sans correction, la tangence mesurée valait 1,6·10⁻³ rad (substitut, stator) et 2,5·10⁻³
     (aube inclinée), et non `angular_tol`. C'était antérieur : master, sur le substitut à 1 mm
     qu'il construit, donne 1,2·10⁻³.
   - La cause : `fillet_detail::skinned` ne contrôlait la normale de la surface approchée que sur
     les arcs de plus de 10³ `approx_tol`, soit 1 cm par défaut ; un congé de moins de ~6 mm de
     rayon n'avait pas sa normale contrôlée (1,9·10⁻³ rad contre l'enveloppe exacte, pour
     3·10⁻⁷ m de position).
   - As built : contrôlée sur les arcs de plus de 10 `approx_tol` (64 tronçons au lieu de 8 sur
     le congé du bout). Tangence mesurée au § 8.5 ; ctest complet plus court (61 s contre 80 s à
     l'essai). Les tests bornent la tangence à 10⁻⁵ et la portion droite à 5·10⁻⁵.
   - **Ce que cela change hors du pied d'aube** (revue) : tout congé approché dont l'arc est plus
     court que 10³ `approx_tol` a désormais sa normale contrôlée.
     - Surfaces plus lourdes : la selle des cylindres croisés à r = 0,005 passe de 74 à 258 pôles
       le long (section circulaire), de 66 à 226 (coniques), de 154 à 226 (G2) aux tolérances
       par défaut ; à 10⁻³ (`approx_tol` et `angular_tol`), de 34 à 50–66 pôles. L'exemple du
       guide sur les tolérances lâches est mis à jour (10⁻⁵ et 66 pôles).
     - Refus `Approximation` (« the normal of the surface cannot be approximated within
       angular_tol ») là où `angular_tol` est plus serré que ce que la subdivision atteint
       (2048 tronçons) : la selle à r = 0,005 avec `angular_tol` = 10⁻⁶, sections circulaire et
       coniques, aux trois échelles. Ces congés étaient livrés hors d'`angular_tol` ; le refus
       suit le contrat des options. La section G2 l'atteint et construit (test
       `normal_of_a_small_fillet_checked`).
     - Sur un catalogue de 189 congés (selle, 5 rayons, 4 sections, 3 jeux de tolérances,
       3 échelles, lois linéaires), ces 9 refus sont les seuls changements ; rien ne passe de
       refusé à construit.
2. **Le critère de `fillet_faces`** (§ 8.4). *Validé le 4 décembre 2026 : oui, le plus large des
   deux critères.*
   - Le premier jet prenait le seul critère de chaîne : une paroi cassée de 0,1 ou 0,5 rad,
     acceptée comme un seul côté avec `angular_tol` 0,6, aurait été refusée `InvalidId`.
   - As built : `angular_tol` ou le critère de chaîne. Ce cas construit comme sur master, testé.
3. **Le volume relu de STEP du morceau de stator.**
   - Le morceau seul revient à 2,3·10⁻⁵ en relatif, quelle que soit la tolérance d'écriture. Congé,
     il revient à 2,3·10⁻⁴ (2 mm), 1,2·10⁻⁴ (1 mm) et 3,3·10⁻⁵ (0,5 mm), quadrature convergée
     (128 à 2048 points). Le solide relu passe `check`.
   - La revue l'attribue à `signed_volume` et non au solide : par classification de 20 000
     points autour du pied, le modèle en mémoire et le relu ne diffèrent en aucun point à
     0,5 mm. Le test borne l'écart à 3·10⁻⁴.
   - Sur le substitut (faces exactes et congés approchés), l'écart est de 2,5·10⁻⁷.
   - *Validé le 5 décembre 2026 : oui.*
4. **Les tolérances aux petites échelles.** À l'échelle 10⁻³ (bouts de 0,6 µm), le substitut
   demande `intersect.tol` à l'échelle : `extrema_tol` vaut 10⁻⁶, absolu. Il demande aussi `tol`
   = 10⁻⁷ k, et non 10⁻⁶ k ; avec 10⁻⁶ k, « the contacts do not bound a band » sur la face du bout,
   jusqu'à l'échelle 5·10⁻³. Les pleines rondes à trois échelles prennent déjà 10⁻⁷ k.
   Antérieur, non corrigé ici. En Python, `FilletOptions` n'expose ni `intersect` ni
   `extrema_tol` : le scénario du § 5 à l'échelle 10⁻³ y est refusé à tous les rayons (« no
   centre line near the edge »), sur master comme ici. *Validé le 5 décembre 2026 : oui.*
5. **Le fichier de 114 ko** dans `tests/in/`, morceau du stator réduit comme celui du rotor 37
   (PR 1). *Validé le 5 décembre 2026 : oui.*

### 8.7 Limites connues de la mesure (antérieures, non corrigées ici)

Relevées par la revue, identiques sur master ; les tests de la PR les contournent.

- **`signed_volume` sur le secteur.** Il se trompe de 10⁻¹⁰ à 3·10⁻⁹ (2·10⁻⁷ à 7,5·10⁻⁶ du volume
  du secteur), quadrature convergée ; le maillage donne la même erreur. Sur l'aube droite à
  0,5 mm, le volume enlevé qu'il donne est négatif (−5,9·10⁻¹⁰, contre +2,3·10⁻⁹ par
  classification) ; à 2 mm, 8 % sous la forme close. Cause probable : la face du moyeu, grande et
  bordée de contacts approchés. Les tests mesurent donc la portion droite par différence de deux
  longueurs, qui annule l'erreur, et le test Python borne le volume enlevé à 10 % de la forme close.
- **`classify`** met dans de rares cas un point du mauvais côté (un point sous la boîte du
  morceau de stator relu classé dedans, un point du fluide du secteur classé dehors) : des rayons
  mal tranchés, pas des solides faux.

## 9. PR 3 : la pièce de coin autour d'une arête vive (as built)

### 9.1 Ce qui refusait

Au sommet de deux arêtes de pied congées et d'une arête vive de l'aube, de convexité opposée à
celle des congés, les deux congés divergent : « two blends at a vertex that neither cut one another
nor meet on the sharp edge ». C'est le cas de tout coin d'aube non arrondi (bord de fuite coupé,
aube à bouts en segments), de 0,1 à 90°. Les quatre coins de l'aube rectangulaire du guide, à
0,1 mm, se construisaient en creux vif, par un onglet.

### 9.2 Décisions validées (6 déc. 2026)

1. **La pièce de coin remplace l'onglet** là où l'arête vive a la convexité opposée à celle des
   congés, et seulement là. Aucun des 26 onglets de ctest n'est touché. Les quatre coins de l'aube
   rectangulaire du guide changent de résultat (News, guide) : roulés à 0,1 mm, refusés à 2 et 1 mm
   par la décision 6 amendée (§ 9.4).
2. **Le cas de 0,3° est un coin convexe de l'aube** (flancs qui se referment vers le bord de
   fuite). Le coin concave de 0,3° (flancs qui s'ouvrent au bord d'attaque) reste refusé par la
   courbe de son onglet, avec un test du refus.
3. **Un coin plus étroit que la limite de `joint`** (10 `tol` plus les `approx_tol`, existante) :
   les deux congés se joignent sur un arc, comme une chaîne, sans face de coin.
4. **Le rotor 37 à 0,1 et 0,2 mm seulement.** À 0,5 mm et au-delà, la face de bord d'attaque de
   0,57 mm est avalée : refus gardé propre et testé.
5. **La normale de l'intrados du rotor 37** : cause trouvée et corrigée (§ 9.3), sans relâcher
   `angular_tol`.
6. **Arête vive inclinée : l'enveloppe seule**, refusée quand elle se replie de plus
   d'`approx_tol`. Amendée le même jour : refusée aussi **dès que le repli atteint un arc, quelle
   que soit sa profondeur** (voie (b) : jamais un solide faux). La coupe selon l'auto-intersection
   est une PR à part, non commencée.
7. **Relecture STEP des coins presque pincés** : une PR du lecteur avant celle-ci
   (`step_reader.md` § 14, branche `fix/step-read-pcurves`), variante courte. Le côté pincé devait
   être rendu pôle exact ici (point 4 du § 14.4 de cette note-là) : essayé, retiré (§ 9.5, point 4).

### 9.3 Construction (`gbs-brep/fillet_corner.h`, `blend_detail::round_corner`)

- **Les boules de fin.** La boule de chaque congé qui touche l'arête vive c, là où son contact sur
  la face qui porte c croise c, dans les paramètres de cette face (`end_ball`). Le congé s'arrête
  sur son arc par cette boule (`EndKind::Round`).
- **La ligne des centres** tourne autour de c d'une boule de fin à l'autre : les points à r de H
  (H décalée de r) et à r de c, à l'angle φ autour de c. Gauss-Newton sur les paramètres du décalage
  et de c, depuis la station résolue la plus proche. La boule touche c telle que la face du premier
  congé l'a (faces cousues à plus de `tol` : rotor 37).
- **La surface** est l'enveloppe de la boule entre son pied sur H et son pied sur c, par `skinned`
  (`approx_tol`, `angular_tol` sur la normale), comme un congé approché. Deux réglages propres à la
  pièce de coin :
  - le pas des différences est de 10⁻⁴ de l'intervalle, avec des dérivées décentrées d'ordre 2 aux
    bouts. Près du côté sur c, les stations bougent à peine plus que l'arrondi de leurs
    coordonnées sur 10⁻⁶ de l'intervalle, et la normale suit leurs dérivées ;
  - la normale n'est pas contrôlée là où le côté sur c ne bouge pas assez pour que l'arrondi de
    ses points sur le pas la laisse à `angular_tol`/4 : |S_v| · pas · `angular_tol` > 4 ε (1 + |p|).
    C'est là où le pied de la boule tourne le long de c ou reste en un point, et la normale y est
    indéfinie. Ailleurs, et entre les points, le contrôle est le même que partout.
- **Le repli** (décision 6). Où c penche sur la normale de H d'un angle λ, la boule qui touche H et
  c dépasse les sections voisines près de c, d'environ 0,13 λ² r. Deux refus (`Geometry`), avec le
  conseil de congéer d'abord l'arête vive :
  - `fold_depth` : les arcs exacts de 33 sections, 130 points resserrés vers les bouts en u³,
    contre les boules de 257 stations du coin et des parties gardées des congés voisins (2 r depuis
    la boule de fin), et les arcs des congés contre les boules du coin. Refus au-delà
    d'`approx_tol` ;
  - `reversed_part` : la normale de la surface faite, S_u × S_v, comparée au sens de la ligne des
    centres vers la surface, tel qu'il est au pied sur H. Le signe est lu en 33 sections et 129
    points par arc, resserrés vers les deux bouts en u³, sans le bout u = 1 (un côté qui peut être
    un point). Refus dès qu'un point est retourné : c'est un signe, sans seuil.

  Un échec d'approximation de `skinned` (`Approximation`) est renvoyé avec la profondeur du repli.
- **Topologie.** c est coupée en Q1 et Q2, les pieds des boules de fin. Sa partie de v au plus bas
  des deux est ôtée. Sa partie Q1–Q2 borde la face de coin et le flanc dont le contact s'arrête le
  plus bas. Si Q1 et Q2 sont à `tol` l'un de l'autre, le côté est une arête dégénérée, aussi lâche
  que le côté de la surface s'écarte du sommet. H est coupée le long de l'arc de contact.

### 9.4 Mesuré (`tests_brep_fillet_sharp_corner`, sondes)

| Cas | Résultat |
|---|---|
| Bloc en L, arête rentrante normale au dessus, r = 0,2 k, échelles 10⁻³, 1, 10³ | construit ; `check` vrai, maillage fermé, STEP relu avec autant de faces ; tangence aux contacts 0, aux arcs ≤ 6·10⁻¹⁰ ; volume ôté égal à la forme close à 10⁻⁴ (`signed_volume`) et 10⁻³ (maillage) |
| Coins de 30 à 179,7° | construits, STEP relu, tangence ≤ 10⁻⁵ |
| Coins de 179,9 à 179,99999°, échelles 10⁻³, 1, 10³ | construits (§ 9.6, point d) : pièce de coin jusqu'à 179,9995°, joint de chaîne au-delà ; `check` vrai, maillage fermé, tangence aux arcs ≤ 3,7·10⁻⁶. STEP relu, 179,9995° compris depuis le lecteur qui garde les pcourbes écrites (master `c39e222`, fusionné dans la branche ; l'ancien lecteur projetait les arêtes de cette face de 8,7·10⁻⁶ rad de large sur un bord d'aire nulle). Refusés avant de 179,92 à 179,9995° |
| Bloc tourné (axe (1, 2, 3), 0,7 rad), 90° | construit aux trois échelles, quel que soit l'arrondi |
| Bloc tourné, 179,7° à 179,99° | construit et tangent (raccord aux arcs ≤ 5,8·10⁻⁷), quel que soit l'arrondi : ±20 ulps sur l'angle de la rotation, aux trois échelles, avec et sans FMA (§ 9.7). Avant, construit **ou refusé** selon l'arrondi (normale retournée au seul point le plus proche de c), et construit sous Linux et Windows avec un raccord de 1,3 à 2,5·10⁻⁵ |
| Congés concaves autour d'une arête convexe (poche en L) | construits ; volume ajouté égal à la forme close |
| Bloc incliné de 1,1° en s'écartant du coin, r 0,1 | construit ; tangence aux arcs 1,5·10⁻⁸ |
| Bloc incliné de 1,1° vers le coin, r 0,1 et 0,2 | **refusé** : tranche retournée sur 2,6 % d'un arc (repli de 5·10⁻⁶ à r 0,1) |
| Bloc incliné de 2,9°, r 0,01 | **refusé** : tranche retournée sur 6,7 % d'un arc |
| Bloc incliné de 5,7°, r 0,2 / 0,002 | **refusé** : repli de 2,5·10⁻⁴ au-delà d'`approx_tol` / surface non approchée (`Approximation`, repli de 2,5·10⁻⁶ donné) |
| Aube à bord de fuite coupé carré, 2, 1, 0,1 mm, échelles 10⁻³, 1, 10³ | construit ; tangence aux contacts 0, aux arcs ≤ 2,3·10⁻⁶ |
| Aube à bouts en segments (26 coins de 7,5 et 15°), 2, 1, 0,1 mm | **refusé** (le moyeu courbe fait pencher les arêtes vives) : à 2 mm, surface non approchée (`Approximation`, repli de 5,4·10⁻⁹ donné, § 9.6, point f ; avant, tranche retournée sur 2,2 %) ; à 0,1 mm, tranche retournée sur 0,13 % d'un arc ; 1 mm non remesuré |
| Aube rectangulaire du guide (1,2 mm d'épaisseur), 0,1, 0,4 et 0,8 mm | construite ; tangence aux contacts 0, aux arcs ≤ 7,6·10⁻⁷ (§ 9.6, point f ; 2,5·10⁻⁵ à 0,1 mm et 2,1·10⁻⁵ à 0,8 mm avant) |
| Aube rectangulaire du guide, 2 et 1 mm | **refusée**, le repli donné (1,5·10⁻⁸ à 2 mm) et le conseil de congéer l'arête : surface non approchée près de l'arête (`Approximation`, § 9.6, point f ; avant, tranche retournée sur 2,6 % et 1,05 % d'un arc) ; avant ce refus, ses arcs avaient des normales opposées |
| Rotor 37 réduit, 0,2 et 0,1 mm | construit ; tangence aux contacts ≤ 4,8·10⁻⁶ ; aux arcs 3,4 et 6,9·10⁻³, l'écart de couture des faces d'aube (2,5·10⁻⁶) sur r |
| Rotor 37 réduit, 0,5 mm | refusé, face de bord d'attaque avalée (décision 4) |
| Rotor 37 réduit, 0,1 mm | construit ; refusé sur master (« do not meet along a curve »). `signed_volume` y donne un volume ôté négatif (−5·10⁻¹¹, contre +1,6·10⁻¹¹ par un maillage fin) : le défaut antérieur de § 8.7 à cette échelle |
| Bloc en L, arête penchée de 10⁻⁷ à 2,5·10⁻⁶ rad (en x et en y), r 0,2 | construit ; volume ôté à 10⁻⁴ de la forme close, maillage par défaut fermé et non replié. Avant `30efcac`, `check` vrai mais volume faux de 15 à 25 % et maillage replié : l'arc d'un congé projeté sur la pièce de coin finissait n'importe où le long de son côté sur c, presque un point ; il est maintenant posé sur la section de bout de la pièce. `classify` de points profonds du solide, faux de 5·10⁻⁷ à 2·10⁻⁶, est juste depuis le correctif de `classify` (§ 9.6, point a) : 300 points par cas contre la parité de deux rayons sur un maillage fin, aucune différence |
| Bloc en L, arête penchée vers le coin, 3·10⁻⁶ rad et plus, r 0,1 et 0,2 | **refusé** : jusqu'à environ 2·10⁻⁵ en y (10⁻⁵ en x à r 0,1, 5·10⁻⁶ à r 0,2), normale retournée au seul point le plus proche de c (§ 9.6, point c) ; au-delà, normale non approchée (`Approximation`, repli donné) ou tranche retournée (repli donné). Stable à ±4 ulps (revue). Mesuré sans le refus du point seul : raccord aux arcs ≤ 3,2·10⁻⁶ |
| Bloc en L, arête penchée en s'écartant du coin, r 0,1 et 0,2 | construit à 3·10⁻⁶ ; en x, refusé de 10⁻⁵ (r 0,2) ou 5·10⁻⁵ (r 0,1) à 5·10⁻³ ; en y, refusé à 10⁻⁴ à r 0,1 seulement (construit à r 0,2 et à 5·10⁻³ depuis le § 9.6, point f) : `Approximation`, le message disant que la boule n'atteint pas sa propre enveloppe (§ 9.6, point e) ; construit à 10⁻² et 2·10⁻² |
| Coin concave de 0,3° (flancs ouverts au bord d'attaque) | refusé, courbe d'onglet (`Approximation`) |
| Aube à nez B-spline entre flancs plans (arêtes vives de 9 et 12°), 0,5, 1 et 2 mm, échelles 1 et 10³ | construite ; tangence aux contacts ≤ 10⁻⁵ ; aux arcs, au droit des pcourbes, ≤ 4,1·10⁻⁶ jusqu'au bout ; là où l'arc se projette, au-dessus de 10⁻⁵ dans les derniers 0,047 r, 0,017 r et 0,0099 r de l'arc (environ 20 µm), près du côté du coin réduit à un point (§ 9.8) |

Le modèle reste inchangé après chaque refus (comptes des faces, arêtes et sommets vérifiés).

**Relecture STEP** (sur la branche après la fusion de master `c39e222`, qui porte le lecteur de
`fix/step-read-pcurves`). Les tests relisent le bloc en L, les coins de 30 à 179,99999° (179,9995°
compris), le bloc incliné de 1,1° en s'écartant (r 0,1) et l'aube à bord de fuite coupé, aux trois
échelles et trois rayons, sauf deux cas laissés sans relecture, des limites connues du lecteur
(`step_reader.md` § 14.4, points 1 et 5) :

- échelle 10⁻³, 1 mm : une boucle du moyeu lue en deçà du paramètre de sa couture (*a loop does not
  reach the parameter of the seam*), le lecteur rend la coque et non le solide ;
- échelle 1, 2 mm : `check` faux, deux arêtes relues à 7·10⁻⁶ et 10⁻⁵ de leur surface (l'`approx_tol`
  de l'écrivain, 10⁻⁵).

À 1 mm à l'échelle 1, en échec avec la branche du lecteur seule, la relecture passe maintenant.

### 9.5 Points à valider (tranchés le 7 décembre 2026)

1. **L'exemption du contrôle de normale là où le pied de la boule s'arrête sur l'arête vive**
   (§ 9.3). Sans elle, le coin de 179,7° (côté pincé) est refusé. Aucune tolérance nouvelle : ε est
   la précision machine, et `angular_tol` existe. Mesuré (revue), normale de la face de coin contre
   la normale exacte à 179,7°, selon la distance relative au côté sur c : 7,3·10⁻⁸ à 0,99 de
   l'arc, 7,5·10⁻⁶ à 1 − 10⁻⁴, 7,5·10⁻⁴ à 1 − 10⁻⁶, 7,4·10⁻² sur le côté ; à 90°, 1,2·10⁻⁶ à
   1 − 10⁻⁶. L'écart ne passe `angular_tol` que sur une bande d'environ 10⁻⁶ de l'arc contre le
   côté, où la normale exacte tourne autour d'un point. *Validé le 7 décembre 2026 : gardée*, et
   étendue aux points de contrôle ajoutés près de ce côté (§ 9.6, point f).
2. **Le pas de 10⁻⁴ de l'intervalle à l'ordre 2 aux bouts, pour la pièce de coin seule.** Au pas
   de 10⁻⁶ des congés, l'arrondi des stations écarte la normale de 1,2·10⁻⁵ sur la section de bout.
   Le pas des congés ne change pas. *Validé le 7 décembre 2026 : gardé.*
3. **`reversed_part` est un échantillon** : 33 sections, 129 points par arc. Une tranche plus
   étroite que l'écart de deux points voisins près de c (3,8·10⁻⁶ de l'arc au dernier point), ou
   entre deux sections, n'est pas vue. Les tranches mesurées vont de 0,13 % à 6,7 % de l'arc.
   *Validé le 7 décembre 2026 : gardé.*
4. **Le côté pincé n'est pas rendu pôle exact** (point 4 du § 14.4 de `step_reader.md`, validé).
   Essayé : les pôles de ce côté posés sur le sommet quand ils en sont tous à `tol`, les arcs
   projetés avant. Sur l'aube rectangulaire du guide à 0,1 mm (`tol` 10⁻⁶ pour r 10⁻⁴), ce
   déplacement retourne la normale au bout d'un arc, ce que `reversed_part` ne voit pas (il lit la
   surface avant). Retiré. Les coins de l'aube à bouts en segments, qui en avaient besoin à la
   relecture, sont de toute façon refusés (décision 6). *Tranché le 7 décembre 2026 : pas fait
   ici ; repris plus tard côté lecteur STEP, par l'autre voie du § 14.4 (le lecteur insère l'arête
   dégénérée).*
5. **L'aube à bouts en segments refusée à tous les rayons, l'aube rectangulaire du guide à 2 et
   1 mm** : toute aube dont les arêtes vives penchent vers le coin, sur un moyeu courbe, est
   refusée, aussi mince que soit la tranche (0,13 % de l'arc à 0,1 mm). Conseil : congéer d'abord
   les arêtes vives (le guide le montre). C'est la conséquence de la décision 6 amendée ; la coupe
   selon l'auto-intersection la lèverait. *Validé le 7 décembre 2026.*
6. **La tangence aux arcs de l'aube rectangulaire à 0,1 mm** est de 2,5·10⁻⁵, au-dessus de 10⁻⁵ :
   construite sans normale retournée, comme avant la décision 6. *Tranché le 7 décembre 2026 : un
   congé livré hors de la tolérance annoncée n'est pas accepté ; corrigé* (§ 9.6, point f).
7. **Côté sur c presque ponctuel, au-dessus de `tol`** (arête penchée de quelques 10⁻⁷ à quelques
   10⁻⁶ rad). Volume et maillage justes depuis `30efcac`, mais `classify` voit dehors des points
   profonds du solide. En faire un point (côté dégénéré) sous la limite d'une jonction répare
   `classify` à 10 `tol`, mais refuse alors le rotor 37 à 0,2 mm (« the contacts do not bound a
   band »). *Tranché le 7 décembre 2026 : corriger `classify`, ni seuil ni refus* (§ 9.6, point a).
8. **Arête penchée de 10⁻⁴ à 5·10⁻³ rad** : refusée dans les deux sens (`Approximation`, la
   normale non approchée à `angular_tol`), construite à 10⁻⁶ et, en s'écartant, à 0,02. Cause : le
   pied de la boule va et revient le long de c, et la normale est contrôlée sur le côté même, là
   où elle suit une dérivée qui passe par 0. Ne plus la contrôler sur ce côté construit ces cas
   (raccord aux arcs ≤ 2·10⁻⁶), mais laisse passer un coin de 179,7° tourné dont les arcs ont un
   raccord de 3·10⁻⁵ à 2,2·10⁻⁴. *Tranché le 7 décembre 2026 : le refus reste, dit comme limite*
   (§ 9.6, point b).
9. **Un point retourné seul** (`reversed_part`), le dernier lu contre le côté presque ponctuel :
   refuse le coin de 179,7° tourné et l'arête penchée de 3·10⁻⁶. Exiger deux points voisins le
   construit, mais avec le raccord du point 8 (jusqu'à 2,2·10⁻⁴). *Tranché le 7 décembre 2026 :
   le refus reste, son message dit pourquoi, sans conseiller de congéer l'arête* (§ 9.6, point c).
10. **Coins de 179,92 à 179,9995°** : refusés (`Vertex`, sans conseil). Leurs arêtes sont
    tangentes pour une chaîne (cosinus à 10⁻⁶), elles vont donc à la jonction, et leurs boules sont
    plus loin l'une de l'autre que sa limite. Le code joint en chaîne sous `tol`, la décision 3 sous
    la limite d'une jonction. Les envoyer à la pièce de coin les construit, mais le raccord aux arcs
    vaut alors 2·10⁻⁵ à 179,99° ; joindre sous la limite d'une jonction laisse un raccord égal à
    la cassure (1,7·10⁻⁵ à 179,999°), au-dessus d'`angular_tol`. *Tranché le 7 décembre 2026 :
    joints en chaîne sous la limite de jonction (décision 3), pièce de coin au-delà* (§ 9.6,
    point d).
11. **Constantes du solveur** (`fillet_corner.h`) : critères d'arrêt et de résidu de Gauss-Newton
    et de Newton, sans effet sur un résultat accepté. Pas de Newton du pied sur c à 10⁻¹⁵ près
    (relatif) ; résidu de ce pied à 10⁻⁹ de |c'| ; boule de fin à 10⁻¹² ; stations à 10⁻¹⁰ (r + tol).

### 9.6 Décisions du 7 décembre 2026 (as built)

La PR est livrée avec ses refus, sans la bande du § 9.5 (voie (c) de la décision 6).

**a. Correctif de `classify`, visible hors des congés.** Le test point-dans-face
(`classify_detail::in_face`) et la recherche de points intérieurs (`interior_points`) coupent des
rayons 2D avec les pcourbes, à la tolérance 10⁻¹⁰ (1 + diagonale de la face). Une pcourbe sur un
intervalle court loin de 0 (la partie d'une arête qui garde le paramètre de l'arête : le côté de la
pièce de coin sur c, de 0,7999998 à 0,8 pour une course de 1,57) bouge de 10⁻⁹ par ulp de son
paramètre : `intersect` ne pose pas le croisement à la tolérance et le perd, la parité s'inverse.
Sur une face plane faite à la main, 122 points intérieurs sur 361 étaient mis dehors ; dans le
solide, des points profonds.

- La tolérance d'un rayon contre une pcourbe est maintenant au moins sa résolution
  (`pcurve_resolution`) : 4 ε max(1, |u1|, |u2|) fois une borne de sa vitesse (les pôles de sa
  dérivée pour une B-spline, enveloppe convexe ; le plus grand de 17 échantillons sinon). C'est la
  précision machine, pas une tolérance nouvelle ; elle ne dépasse la tolérance des rayons que là où
  le croisement était perdu, et rien ne change ailleurs.
- Tests : la face faite à la main (côté sur [c − s ; c], c = 0,8 et 100, s de 1 à 10⁻⁹ ;
  `classify`, `FaceClassifier`, `interior_points`), qui échoue avec l'ancien `classify.h` ; le
  bloc penché de 10⁻⁷ à 2,5·10⁻⁶ rad, `classify` contre la parité de deux rayons sur un maillage
  de déflexion 10⁻⁶, aucune différence sur 300 points par cas. Les booléens passent par `classify` :
  ctest entier.
- Ni seuil sur Q1–Q2 ni refus : le côté court reste une arête.

**b. Arête penchée de 10⁻⁴ à 5·10⁻³ rad** : le refus reste (`Approximation`), dit comme limite
(guide, `limits.md`).

**c. Un point retourné seul.** Le refus reste. Pour le bloc tourné presque plat, l'arrondi décidait s'il jouait ; il ne joue plus depuis le § 9.7, le coin construit et tangent. Quand, sur chaque section, seul le point lu le plus
près de c est retourné (`Reversed::alone`), le message le dit : la normale y est laissée
indéterminée par l'arrondi, le côté sur c étant presque un point, et les arcs peuvent rejoindre les
congés au-delà d'`angular_tol` ; il ne conseille pas de congéer l'arête, presque droite ou presque
plate. Mesuré sans ce refus : le bloc tourné, de 10⁻⁵ à 2,5·10⁻⁴ (179,7° à l'échelle 10³, 179,99°
aux trois échelles), d'où le refus ; mais l'arête penchée de 3·10⁻⁶ à 10⁻⁵ rad n'aurait que
3,2·10⁻⁶ : elle est refusée aussi, une limite.

**d. Coins presque plats.** Deux arêtes tangentes pour une chaîne (cosinus à 10⁻⁶ près, coins à
moins de 0,08° du plat) dont la troisième arête sépare les congés : jointes en chaîne là où `joint`
les joint (`joins` : contacts et arcs sous la limite de jonction, 10 `tol` plus les `approx_tol`),
pièce de coin au-delà. Les coins de 179,92 à 179,9995° étaient refusés ; ils sont construits, à trois
échelles (§ 9.4). L'écart des arcs vaut environ r θ (θ la cassure du coin) : « plus plat », c'est
θ sous environ 10 `tol` / r, et le joint garde la cassure θ. À r = 10⁻³ et `tol` 10⁻⁷, un coin de
179,95° est joint avec une cassure de 8,7·10⁻⁴ rad (87 fois `angular_tol`) ; master joignait même
179,9° à ce rayon, que la PR passe à la pièce de coin. `joins` n'exige pas de cassure sous
`angular_tol` (revue, F-1) : laissé tel quel.

- **Écart à la décision 3, validé le 7 décembre 2026.** Pour deux arêtes *non* tangentes, le code joint toujours
  sous `tol` seulement, pas sous la limite de jonction : le rotor 37 à 0,1 mm a un coin non tangent
  de 1,6·10⁻⁵ (boules), sous la limite de 2,1·10⁻⁵ ; joint en chaîne, il est refusé (« the
  contacts do not bound a band »), alors que la pièce de coin le construit.
- **Le pas des dérivées de la pièce de coin** (point 2 du § 9.5) : 10⁻⁴ de l'intervalle, mais au
  moins ε^(1/3) en φ (radians), le pas usuel des différences d'ordre 2, et au plus le quart de
  l'intervalle (le gabarit décentré y reste). Sur un intervalle de 1,7·10⁻⁵ rad (179,999°),
  10⁻⁴ de l'intervalle laissait l'arrondi des stations tourner la normale près de c de 2·10⁻⁴
  (profil en 1/(1 − u)). Ce plancher et ce plafond sont nommés ici : ce sont des pas de
  différences, pas des tolérances. Effet de bord : le bloc tourné à 179,7°, refusé sur un point
  seul aux échelles 10⁻³ et 1, est construit (raccord ≤ 2,7·10⁻⁶).

**e. Le message d'un refus sans repli** (revue de `9269ea8`, A-2). Une arête qui s'écarte du coin
n'a pas de repli : la profondeur mesurée par `fold_depth` y est un arrondi, de 1,7·10⁻¹⁶ à
5·10⁻¹⁶. Le message d'un refus ne parle du repli, et ne conseille de congéer l'arête, que si la
profondeur dépasse l'arrondi des distances mesurées : 4 ε (r + |centre de la boule de fin|), la
même forme que le critère de `skinned`. Sinon il dit que la boule n'atteint pas sa propre
enveloppe (à l'arrondi). *Seuil validé le 7 décembre 2026.* Le cas qui restait, penchée de
5·10⁻³ en s'écartant (y), sa profondeur mesurée de 1,9·10⁻¹³ au-dessus de cet arrondi et son
message donnant le repli, est construit depuis le point f, à r 0,1 et 0,2 (raccord aux arcs
≤ 10⁻⁷).

**f. La tangence aux arcs de l'aube du guide** (point 6 du § 9.5). Un seul coin sur quatre, à
0,1 mm (2,5·10⁻⁵) comme à 0,8 mm (2,1·10⁻⁵) : l'arrondi, pas la géométrie, les quatre coins étant
symétriques. Mesuré :

- l'écart est sur la face de coin, contre c, à 0,98–1 de l'arc, sur sa section de bout et déjà à
  l'intérieur (1,4·10⁻⁶ à s = 0,99 de l'intervalle) ; le congé est exact à 10⁻¹³ ;
- il croît comme l'inverse du pas des différences : 1,8·10⁻⁴ au pas 10⁻⁵, 2,5·10⁻⁵ à 10⁻⁴,
  3·10⁻⁶ à 10⁻³. Les stations sont résolues à la précision machine ; la dérivée du pied sur c a
  une composante en travers de c de 8,8·10⁻¹⁴, un ulp de sa coordonnée sur le pas ;
- l'arc rejoint c sous un petit angle, la pente de c sur la normale du moyeu (6·10⁻³ rad) : S_u
  et S_v y sont presque parallèles, et la normale près de c suit la part de S_v en travers de c,
  quelques 10⁻⁹ de l'intervalle. Cet ulp la tourne de 2,5·10⁻⁵.

Deux corrections, sans tolérance nouvelle :

1. **Le pied se déplace le long de c.** La station porte la tangente de c telle que la face l'a
   (`Station::along2`), et `skinned` prend la dérivée du pôle de l'arc sur c le long d'elle
   seule. Cela retire l'arrondi en travers de c ; la tangence aux arcs tombe à ≤ 7,6·10⁻⁷ de 0,1
   à 0,8 mm.
2. **La normale contrôlée aussi près du côté sur c**, à 2⁻ʲ de l'arc (j de 4 à 12) : elle y tourne
   vite, et le contrôle aux huitièmes de l'arc ne la voyait pas. Sur l'aube du guide, la normale de
   la face de coin s'y écartait de la normale exacte de 8·10⁻⁶ à 0,1 mm, 1,1·10⁻⁵ à 0,4 mm et
   2,9·10⁻⁴ à 0,8 mm, à 0,992–1 de l'arc ; les intervalles y sont maintenant resserrés, et
   l'écart vaut au plus 4,9·10⁻⁶ partout. Ces points suivent l'exemption du point 1 du § 9.5 (la
   même règle, |S_v| · pas · `angular_tol` ≤ 4 ε (1 + |p|), évaluée en chacun) : sans elle, les
   coins presque plats, dont le côté sur c est un point, sont refusés pour une normale indéfinie
   à 2·10⁻⁷ de ce point.

Ce que cela change, mesuré contre la tête précédente (ctest, sonde des pentes à r 0,1 et 0,2, en
x et en y, de 3·10⁻⁶ à 2·10⁻² rad) :

- rien de ce qui était construit n'est refusé : le rotor 37 réduit à 0,2 et 0,1 mm, l'aube du
  guide à 0,1 mm (et jusqu'à 0,8 mm), les blocs, les coins presque plats ;
- construits, refusés avant : l'arête penchée en s'écartant de 10⁻⁴ (y, r 0,2) et de 5·10⁻³ (y,
  r 0,1 et 0,2), et un bloc tourné de plus (9 construits sur 12 au test, contre 8) ;
- refusés autrement, avec le même conseil : l'aube rectangulaire du guide et l'aube à bouts en
  segments à 2 mm, l'arête penchée de 5·10⁻³ vers le coin (y, r 0,1) ne sont plus refusées pour
  une tranche retournée (`Geometry`) mais parce que la surface n'est pas approchée
  (`Approximation`), le repli donné et le conseil de congéer l'arête : la normale qui tourne vite
  près de l'arête où le repli atteint les arcs est vue avant la tranche ;
- le contrôle de plus ne porte que sur la pièce de coin (`still`) ; les congés ne changent pas.

**g. Les formes d'un refus de coin.** Tout refus de la surface du coin (`corner_piece`, ceux qui conseillent de congéer l'arête et les autres) nomme dans
`shapes` les deux arêtes congéées qui s'y rejoignent, puis l'arête vive : celle dont parle le
conseil « fillet that edge first ». Les deux premières formes ne changent pas. Le conseil se suit
depuis l'erreur seule, un coin à la fois (test Python : l'aube du guide à 2 mm, ses quatre arêtes
vives arrondies une à une depuis les refus, puis son pied construit) ; l'exemple du guide ne cherche
plus le sommet commun. Les refus antérieurs de `blend.h` à un tel sommet (pas de face entre les
congés, une arête vive sans pcourbe, `round_corner`) gardent leurs formes : le sommet, les deux
arêtes, l'arête vive.

**Limites relevées par la revue de `9269ea8`, non corrigées ici** (la première validée comme
limite le 7 décembre 2026) **:**

- **Maillage : un triangle dressé contre la face de coin** (drapeau `folded`), pour une arête qui
  s'écarte du coin de 10⁻³ à 2·10⁻² rad, à certaines déflexions (déjà sur `77f6b1c`), et sur l'aube
  rectangulaire du guide de 0,2 à 0,8 mm (3 ou 4 triangles, revue de `231ce0f`, cause non cherchée). Mesuré : 1 à
  3 sommets, sur le côté u = 1 (sur c) ou tout près (u ≈ 0,995), à 90,6 à 94,6° de la normale de
  la surface, des triangles de 4·10⁻⁹ à 1,3·10⁻⁷ d'aire. La normale de la surface y est juste
  (perpendiculaire à c à 10⁻¹¹ près). Ce sont de vrais éclats, pas un drapeau trop sensible : deux
  sommets sur le côté court sur c (5·10⁻⁴ à r 0,2 et 2·10⁻²), le troisième loin dans l'éventail des
  arcs qui partent de c. Une limite du mailleur près d'un côté presque ponctuel ; les volumes sont
  justes.

  **Règle du mailleur (as built, 14 décembre 2026).** Le mailleur n'insère plus de points sans fin
  sous une surface qui se replie sur elle-même :
  - une fois que le nombre de triangles pliés à leur centroïde n'a pas baissé pendant 4 passes,
    ceux dont tous les côtés sont sous la déflexion sont laissés tels quels, pour toute la face ;
  - le drapeau `folded` les signale, ou `incomplete` pour une face que le raffinement n'a pas
    finie (`mesh` ne met pas une face `incomplete` dans `folded`).

  « 4 passes » est un nombre nouveau, non relié à une tolérance. Effets mesurés contre master
  `4c499e5`, test seul :
  - nez B-spline (`arcs_round_a_nose_of_b_spline`) à 0,5 mm, avec et sans FMA : les paires de
    triangles voisins aux normales opposées passent de 130 685 à 136 326 selon l'échelle à 154, et
    le test de 39 s à 3,8 s. À 1 et 2 mm, 40 paires, comme avant ;
  - bord de fuite carré : 6,8 s deviennent 6,4 s, sans gain net.

  Limites :
  - des triangles pliés restent, petits et signalés.
  - Sans FMA, le bord de fuite carré à 0,1 mm (échelles 1 et 1000) a une face qui finit
    `incomplete`, le maillage fermé :
    - le raffinement s'arrête vers 4 000 points (3 805 et 4 470), aucun point n'étant plus
      insérable ;
    - restent 168 et 189 triangles pliés hors de la règle, de côtés jusqu'à 11,5 déflexions ;
    - leurs points candidats tombent à moins de `eps` d'un sommet en (u, v) mis à l'échelle
      (`ConstrainedDelaunay::insert` rend ce sommet), le paramétrage s'étirant là.
  - Master finit cette face à `max_points` (200 000), `incomplete` aussi, avec les mêmes grands
    plis (jusqu'à 11,5 déflexions). Il garde en plus 59 000 à 66 000 triangles pliés et 57 000 à
    63 000 hors du critère de qualité. La règle ne rend donc pas cette face plus grossière : avec
    elle, tous ses autres triangles tiennent les critères.
  - Une variante qui réarme la règle quand le compte rebaisse a été essayée et écartée : le nez
    passe alors à 337 paires pliées à 0,5 mm.
- **Relecture STEP des arêtes écartées** : mesuré par la revue, `check` faux après lecture
  (*same_parameter_violated*, 1,6·10⁻⁵ pour un `approx_tol` d'écriture de 10⁻⁵), déjà avec les
  fichiers de `77f6b1c` ; l'écart de 10⁻³ (y, r 0,2) lève *Surface V eval … out of bounds* avec les
  deux lecteurs. À reprendre avec le lecteur STEP. Le cas du test (1,1°, r 0,1) se relit valide
  après la fusion de master `c39e222` ; les cas de la revue n'ont pas été remesurés.
- **`pcurve_resolution`** est recalculée à chaque rayon pour chaque co-arête, avant le filtre des
  boîtes. Le surcoût n'est pas mesurable sur les tests ; la garder dans `CoEdgeBoxes` l'éviterait
  sur des faces à B-splines de beaucoup de pôles.

### 9.7 CI de la PR 286 : coin presque plat tourné (7 déc. 2026, as built, validé le 7 décembre 2026)

Sur Linux et Windows, le bloc tourné à 179,99° était construit avec un raccord aux arcs de 1,3 à
2,5·10⁻⁵, au-dessus d'`angular_tol` ; sur macOS, refusé (point seul retourné, § 9.6, point c).
Reproduit sans FMA (`-ffp-contract=off`) et en décalant l'angle de la rotation de ±20 ulps :
à 179,99°, 2 à 4 coins construits sur 41 selon l'échelle, les autres refusés ; un tirage, pas la
géométrie.

**Cause.** Le côté du coin sur c est un point (c normale au plan H) et toutes les sections y sont
tangentes à c : les deux derniers pôles de chaque arc (le pied p2 et le coin des tangentes, sur la
droite de c) sont fixes, et la surface ne bouge, près de ce côté, que comme le carré de la distance
à lui (|S_v| ≈ r (1 − u)², 1,9·10⁻⁷ à 2⁻¹⁰ de l'arc, r 0,2). La normale y suit donc la moindre
erreur de S_v en travers de c, et trois arrondis en donnaient une de l'ordre de ε |x| / Δv
(|x| la taille des coordonnées, Δv l'intervalle de nœuds le long du coin, 2·10⁻⁵ rad à 179,99°) :

1. **L'évaluation des dérivées** (`ders_span`, A4.4) : Σ N'_i P_i sur les pôles mêmes, dont
   l'arrondi des coordonnées est multiplié par les dérivées des fonctions de base, de l'ordre du
   degré sur l'intervalle. Mesuré : la même surface translatée pour que le sommet soit à l'origine
   donne un écart de normale de 4·10⁻⁸ à 2⁻¹⁰ de l'arc, contre 1,7·10⁻⁵ ;
2. **le pied des stations** : résolu à 1 à 3 ulps près du paramètre de c d'une station à l'autre ;
3. **l'interpolation de Hermite** (`interpolate`) résout un système linéaire : une rangée de pôles
   égaux en sort écartée de l'arrondi des coordonnées.

Sur le bloc aligné, les coordonnées en travers de c sont des zéros exacts et l'arrondi ne porte que
le long de c (selon S_u), sans effet sur la normale : d'où la différence entre les deux blocs. Le
contrôle de tangence ne le voyait pas : `skinned` ne contrôle ni les sections de bout (les arcs
mesurés par le test) ni les points non résolus près du côté immobile (§ 9.3), et `reversed_part`
lit un échantillon (§ 9.5, point 3), d'où le tirage selon la plate-forme.

**Correctifs** (aucune tolérance nouvelle) :

1. **Les dérivées d'une surface B-spline prises sur les différences de ses pôles**
   (`gbs/basisfunctions.ixx`, `ders_span`). Une dérivée en v est sommée sur les pôles moins le
   premier pôle de leur colonne dans l'intervalle ; une dérivée en u seule, moins le premier de leur
   rangée. Même valeur mathématique (les dérivées des fonctions de base somment à zéro), mais les
   différences de pôles voisins sont exactes quand ils sont proches. Les valeurs (ordre 0) ne
   changent pas, au bit près. **Visible hors des congés**, mais seulement sur `derivatives()` (de
   toute surface B-spline) et sur `value(u, v, du, dv)` d'une surface rationnelle ; pas sur
   `value(u, v, du, dv)` d'une surface polynomiale (`eval_value`), ni sur les courbes (une PR à
   part, plus tard). Le gain est exact pour une surface polynomiale : ses dérivées ne dépendent plus
   de sa place (test `derivatives_do_not_move_with_the_surface`, égalité au bit d'une surface et de
   sa translatée exacte de 10³, tous ordres et dérivées mixtes ; 12 479 écarts sur 12 540 avant).
   Pour une surface rationnelle, il n'y en a que là où ses pôles pondérés se répètent, comme le côté
   ponctuel du coin : la règle du quotient garde l'arrondi du point, et loin de l'origine l'erreur
   ne baisse pas (revue de `2869bec`). Coût mesuré (sonde de la revue, 20 000 points, degrés 3 et
   5) : de −3 à +7 % sur les dérivées.
2. **Le pied sur c épinglé** (`fillet_corner.h`, `pinned`) : quand les stations résolues (celles
   de `fold_depth` et les 65 de `knot_breaks`) ne s'écartent pas de plus que l'arrondi du paramètre
   de c, 4 ε (|t₀| + longueur de l'intervalle de c), le pied de toutes les stations est celui de la
   première, au bit près. La même forme que le seuil du § 9.6, point e. Ce n'est pas le pôle exact
   essayé au § 9.5, point 4 (pôles posés sur le sommet à `tol` près, après coup) : ici, seulement à
   l'arrondi, et avant le skinning.
3. **L'interpolation de Hermite écrite pôle par pôle** (`fillet.h`, `hermite_c1`) : Pᵢ + hᵢ/3 Dᵢ,
   Pᵢ₊₁ − hᵢ/3 Dᵢ₊₁, nœuds doubles, au lieu du système linéaire. Mathématiquement la même courbe ;
   des valeurs égales et des dérivées nulles donnent des pôles égaux au bit. Tous les congés
   approchés (`skinned`) passent par là.

Les trois sont nécessaires (balayage ci-dessous, à 179,99°) : sans l'épinglage, 6 à 12 coins sur 41
refusés selon l'échelle ; sans `hermite_c1`, 14 à 16 ; sans les différences de pôles, l'écart de
normale reste de 10⁻⁵ à 2⁻¹⁰ de l'arc.

**Mesuré.**

- Bloc tourné, 90°, 179,7°, 179,9° et 179,99°, échelles 10⁻³, 1 et 10³, angle de la rotation
  décalé de −20 à +20 ulps (41 tirages) : **492 construits sur 492**, avec FMA comme sans
  (`-ffp-contract=off`) ; raccord aux arcs et aux contacts ≤ 5,8·10⁻⁷ (1,7·10⁻⁸ à 90°).
- Profil, 179,99°, échelle 1, un tirage (−6 ulps) : écart de la normale de la face de coin à la
  normale exacte de la boule ((p − centre) / r), à u = 1 − 2⁻¹⁰ sur les deux sections de bout, de
  1,7·10⁻⁵ et 1,25·10⁻⁵ à 5·10⁻⁸ et 5·10⁻⁷ (une sonde, pas le test). Il croît comme 1/(1 − u)
  (l'arrondi du pôle du coin des tangentes), 1,4·10⁻¹ à 2⁻²⁸, sans retournement. La revue mesure
  de bout en bout un raccord ≤ 1,4·10⁻⁶ jusqu'à 2⁻¹⁰ de l'arc, et au-dessus de 10⁻⁵ de 2⁻¹³ à 2⁻¹⁶
  du côté sur c, où la normale n'est pas contrôlée.
- Le test (`a_corner_turned_off_the_axes`) exige maintenant le coin construit et tangent à
  chaque angle, sur six tirages (0, −17, −6, −2, +5 et +17 ulps), 72 cas ; il donne le plus
  grand raccord aux contacts et aux arcs (999 points intérieurs par arc) : 5,3·10⁻⁷ avec FMA,
  4,3·10⁻⁷ sans.
- **Refus changé de raison** : l'arête penchée de 5,7° à r 0,002 (`refuse_a_folding_corner`),
  refusée comme surface non approchée (`Approximation`), l'est avec FMA comme tranche retournée sur
  12,5 % d'un arc (`Geometry`) ; sans FMA, toujours `Approximation`. Le même repli vu par l'un ou
  l'autre contrôle, le même conseil et l'arête vive nommée : le test accepte les deux, comme pour
  l'arête de 2,9°.

**Points validés (7 et 8 décembre 2026).**

1. Le changement de `ders_span`, dans `gbs` même, hors du noyau BREP (la revue proposait une PR à
   part, fusionnée avant). *Validé : gardé dans la PR 286, avec son test.*
2. Le seuil de l'épinglage, 4 ε (|t₀| + longueur de c) : l'arrondi du paramètre, pas une tolérance.
   *Validé.*
3. `hermite_c1` à la place d'`interpolate` dans `skinned`. *Validé.*
4. Le refus du point seul retourné (§ 9.6, point c) reste, pour l'arête penchée vers le coin de
   3·10⁻⁶ à 2·10⁻⁵ rad ; il ne joue plus sur le bloc tourné. *Validé.*

### 9.8 Arcs du substitut : nez B-spline (7 déc. 2026, as built, validé le 7 décembre 2026)

Sur le substitut d'un bord d'attaque (un nez B-spline entre deux flancs plans, arêtes vives de 9
et 12° normales au moyeu, congé de pied de 0,5, 1 et 2 mm), les deux arcs entre le congé du nez
et les pièces de coin semblaient casser près de leur bout sur l'arête vive : écart de normale de
6,3·10⁻⁴ à 0,995 de l'arc, 1,6·10⁻² à 0,999, 7·10⁻² à 0,9995 (0,5 mm), mesuré là où le point de
l'arête se projette sur chaque face. Inchangé par les correctifs du § 9.7 (mêmes chiffres).

**Cause.** Pas un pli entre les faces, mais la mesure par projection près du côté du coin réduit à
un point :

- l'arête de l'arc est l'iso de bout du congé (`round_corner`), sur la surface du congé au bit ;
  sa pcourbe sur le coin est posée sur la section de bout du coin (v = a ou b), u le pied de chaque
  point sur elle (§ 9.4, `30efcac`). Le congé du nez est une surface B-spline, approchée des boules
  dans `approx_tol` ; la section de bout du coin est la boule exacte résolue (§ 9.3). Les deux
  diffèrent de l'approximation du congé : l'arête est à 1,6·10⁻¹¹ de la surface du coin ;
- près de ce côté, le coin ne bouge le long de v que comme r (1 − u)² (§ 9.7). Projeté sur le coin,
  le point de l'arête atterrit à Δv ≈ d / (r (1 − u)²) de sa section de bout (d l'écart, 1,6·10⁻¹¹),
  6,3·10⁻⁴ à 0,995 de l'arc et 1,6·10⁻² à 0,999, et la normale y tourne avec v ;
- **au droit des pcourbes** (sans projection), le raccord reste ≤ 4·10⁻⁶ jusqu'au bout (3,7·10⁻⁶ au
  point même) : l'écart propre de la normale du congé du nez à celle de sa boule, sous
  `angular_tol`.

Côté flanc, le congé est un cylindre exact : l'arête est sur le coin à 10⁻¹⁵ près, et Δv reste
négligeable jusqu'au dernier point. Le contrôle de la peau du coin à 2⁻ʲ de l'arc (§ 9.6, point f)
ne le voit pas : il compare le coin à sa propre boule exacte, à ses propres paramètres, et ils
s'accordent (≤ 4·10⁻⁷ jusqu'à 2⁻¹⁴, sonde).

**Décision proposée : pas de correctif de géométrie, pas de refus.** Les faces sont tangentes le
long de l'arête au sens du BREP (les normales aux pcourbes, sous `angular_tol` jusqu'au bout) ;
l'arête est sur les deux surfaces dans sa tolérance. Le point du bout est un point singulier du coin
(sa normale y est indéfinie, toutes les sections tangentes à c) : un lecteur qui projette
l'arête sur le coin y voit la normale tourner sur quelques dizaines de µm. Faire coïncider la
section de bout du coin avec l'iso du congé (le coin bâti sur l'arc du congé, non sur la boule
exacte) ramènerait d à l'arrondi et la portée à environ √(10⁻¹⁶/10⁻¹¹) ≈ 3·10⁻³ fois la longueur
actuelle (Δv ≤ `angular_tol` pour 1 − u ≥ √(d / (r `angular_tol`))) : une PR à part, si la mesure
par projection doit tenir plus près du bout.

**Mesuré** (test `arcs_round_a_nose_of_b_spline`, 3 999 points intérieurs par arc, quatre arcs
congé–coin par cas, avec FMA comme sans) :

| r | raccord aux pcourbes | tangence par projection tenue jusqu'à |
|---|---|---|
| 0,5 mm | ≤ 4,1·10⁻⁶ | 0,047 r du bout (24 µm) |
| 1 mm | ≤ 1,0·10⁻⁶ | 0,017 r (17 µm) |
| 2 mm | ≤ 1,3·10⁻⁶ | 0,0099 r (20 µm) |

Mêmes valeurs (en r) aux échelles 10⁻³ et 10³. Le test exige le raccord aux pcourbes sous
`angular_tol` et la tangence par projection au-delà de 0,1 r du bout. Le substitut est construit au
premier essai : le second essai de la face étroite (§ 10) ne le touche pas.

**Point validé (7 et 8 décembre 2026).** La définition de la tangence d'un arc au bout ponctuel
d'un coin : au droit des pcourbes (tenue jusqu'au bout), la projection seulement hors de quelques
dizaines de µm du point. *Validé : la tangence est lue aux pcourbes ; pas de correctif de géométrie
ni de refus.* Suite possible, dans une PR à part : la section de bout du coin bâtie sur l'iso du
congé plutôt que sur la boule exacte.

## 10. PR 4 : la face plus étroite que la boule (as built)

### 10.1 Ce qui refusait

Le morceau de rotor `tests/in/blade_root_leading_edge.json` (bord d'attaque de 0,57 mm le long du
moyeu et de 0,09 mm de rayon, entre deux arêtes vives de 9,4 et 12,3°) était construit à 0,1 et
0,2 mm (PR 3), refusé dès 0,5 mm : *a contact runs off its face*. Deux causes, mesurées sur
sonde :

1. **Le support trop court.** `support` prolonge la face de `reach` divisé par la plus petite
   vitesse le long de la pcourbe. Sur le bord d'attaque, cette vitesse est celle du sens long de la
   B-spline : le prolongement en travers ne couvre qu'une petite part de `reach` mesuré sur la
   surface, et le contact de la boule qui roule autour du nez sort de la boîte.
2. **La mauvaise branche de la ligne des centres.** La branche, et ses bouts, étaient choisis au
   plus près de l'arête (milieu, sommets). Autour d'un nez plus étroit que la boule, l'arête est
   près du centre de courbure de la ligne des centres : la projection y est mal posée et prend une
   autre branche.

Une troisième cause, indépendante, refusait le flanc d'un congé dont la ligne des centres est
parcourue inégalement près de son bout (`Approximation`, la normale) : les dérivées des stations
aux bouts, différences du premier ordre, s'y trompent du pas fois la dérivée seconde, quels que
soient les tronçons voisins.

### 10.2 Décisions (7 décembre 2026)

1. Le correctif du flanc en second essai seulement : l'ordre 2 partout amplifiait l'arrondi des
   stations (8 tests ctest et un pytest changeaient). Le refus de la selle des cylindres croisés à
   `angular_tol` 10⁻⁶ devient une construction juste ; ses deux tests contrôlent la normale
   mesurée.
2. La voie A en second essai, sur le seul refus *a contact runs off its face* : appliquée partout,
   elle cassait trois exemples Python et deux tests (`full_round`).
3. Pas de substitut sur moyeu courbe dans cette PR ; noté en limite.

### 10.3 Construction (`gbs-brep/fillet.h`)

**Second essai de la peau** (`fillet_detail::skinned`, paramètre `second`). Une peau hors des
tolérances au plafond des tronçons (2048) est refaite une fois, les dérivées aux nœuds à moins d'un
pas des bouts prises décentrées d'ordre 2, vers l'intérieur (les gabarits d'avant restent : bout
d'une section G2, `ends2`, plis). Le contrôle est le même code aux deux essais : la surface finale
contre les sections exactes des stations, normale à `angular_tol` / 2 et position à `approx_tol` /
2 près, 3 points par tronçon et 9 au moins en travers. Refusée encore, la peau rend le refus du
premier essai, à l'identique (messages et raisons inchangés). La direction des gabarits aux plis
est corrigée au passage (en arrière avant un pli, comme avant ; le correctif d'origine la
retournait dans la première moitié).

**Second essai du congé** (`fillet_detail::reached_again`, `fillet_once`, `fillet_law_once`).
`fillet` et `fillet_law` gardent leur signature ; leur corps devient `fillet_once` /
`fillet_law_once` avec `reached`. Le premier essai est celui d'avant (`reached` faux). S'il refuse
`TooLarge` avec *a contact runs off its face* (`ran_off`), le congé est refait une fois avec
`reached` vrai :

- **(ii) le support atteint** (`support`, `reached`) : de chaque côté de la bande de la pcourbe,
  dans chaque direction, on marche sur la surface prolongée le long de 5 lignes en travers de la
  bande, par pas de `reach` / 64 divisés par la vitesse locale, jusqu'à 4096 pas ; on s'arrête où la
  longueur parcourue atteint `reach`, ou avant que la normale ne se retourne (n · n₀ < 0, plus d'un
  angle droit depuis la bande : le prolongement polynomial d'un nez très courbé s'enroule). On
  garde la plus lointaine des 5 lignes ; `reach` / vitesse là où aucune normale ne se mesure ;
- **(i) la branche au plus près des boules** (`centre_at`, rayon constant) : au milieu et aux
  bouts de l'arête, le centre de la boule dans le plan normal à l'arête, résolu par Gauss-Newton
  sur les deux décalages (4 inconnues, les paramètres des contacts), depuis les pcourbes de
  l'arête, le rayon grandi en 8 pas comme pour les stations d'un rayon variable. Accepté si le
  résidu est sous 10⁻¹² (1 + |e(u₁)| + r) et le centre à moins de `reach` de l'arête ; sinon le
  point de l'arête, comme au premier essai. Le rayon variable résout déjà ses boules dans le plan
  normal : seul (ii) change pour lui.

Refusé encore (`BuildFailure`), le second essai rend le refus du premier ; un arrêt demandé
(`Cancelled`) pendant le second essai reste l'arrêt, et toute autre exception (erreur interne,
mémoire) remonte telle quelle (revue de `feb1ba7`, R-1). Le congé du second essai passe par les mêmes
contrôles (`check_on_face`, `skinned`, la topologie ensuite).

**Pas de tolérance nouvelle.** Les nombres ci-dessus sont des pas et des bornes de recherche,
nommés ici : 5 lignes, `reach` / 64, 4096 pas, le demi-tour de la normale (n · n₀ < 0), 8 pas de
rayon, le résidu 10⁻¹² (1 + |e| + r) (le seuil de convergence de `gauss_newton` ailleurs dans
`fillet.h`).

### 10.4 Mesuré

ctest 1231/1231 avec FMA et sans (`-ffp-contract=off`), pytest 249/249 (§ 10.7), après la fusion de
la PR 286 (`8545457`). Ce qui change contre la base (`10d23f3`), dans les tests :

- **Construits, refusés avant :** le morceau de rotor à 0,5 et 1 mm (`fillet` des trois arêtes du
  pied) ; la géométrie de l'arête moyeu / bord d'attaque seule à 1 et 2 mm
  (`leading_edge_continued_below_its_root`, dont le congé seul reste refusé : *a blend wider than
  a face at an end of its edge*) ; la selle à `angular_tol` 10⁻⁶ (cercle et conique, r 0,005 en
  C++, 0,15 dans `fillets.py`).
- **Rien d'autre ne change.** Aucun refus ne change de message ni de raison ; aucune construction
  n'est refusée.

Le morceau de rotor (`tests_brep_fillet_narrow_face`, `leading_edge_of_a_rotor`) :

| r | faces faites | cassure aux contacts | cassure aux arcs (projection / pcourbes) | relu STEP |
|---|---|---|---|---|
| 0,5 mm | 5 | 3,8·10⁻⁶ | 1,30·10⁻³ / 1,30·10⁻³ | oui |
| 1 mm | 5 | 3,4·10⁻⁶ | 5,9·10⁻⁴ / 5,9·10⁻⁴ | oui |
| 2 mm | refusé *a contact runs off its face* (`TooLarge`), modèle inchangé | | | |

La cassure aux arcs reste sous l'écart de couture des faces (2,5·10⁻⁶) sur r, le critère de la PR 3
(2,5·10⁻⁶ / r : 5·10⁻³ à 0,5 mm). Elle est la même lue aux pcourbes et par projection : une cassure
des faces données, non l'effet de la lecture par projection près du point d'un coin (§ 9.8). À
2 mm, c'est le contact sur le moyeu du congé d'un flanc qui sort du moyeu : le morceau fait 6 mm de
côté.

**Rejoué après la fusion de la PR 286** (`ders_span`, épinglage, `hermite_c1`) : les mesures de
cette section ne changent pas, avec FMA comme sans. Morceau de rotor : contacts 3,8·10⁻⁶ et
3,4·10⁻⁶, arcs 1,30·10⁻³ et 5,9·10⁻⁴ (aux pcourbes de même), refus à 2 mm inchangé, volume ôté
au bit près ; selle : 3,2·10⁻⁷ et 4,4·10⁻⁷ à 10⁻⁶, 1,5·10⁻⁷ et 1,4·10⁻⁷ à 3·10⁻⁷, 3,9·10⁻⁸ et
4,6·10⁻⁸ à 10⁻⁷ (cercle, conique ; en travers de l'arc 3,2·10⁻⁷, 1,8·10⁻⁷ et 3,9·10⁻⁸) ; secteur :
les mêmes refus, mot pour mot.

Le secteur complet du rotor 37 (sonde hors dépôt, 0,1 / 0,2 / 0,5 / 1 / 2 mm) : refusé à tous les
rayons au coin flanc 1 / bord de fuite (*turns back on itself*, 16 à 18 % d'un arc, l'arête vive
penchée), plus jamais *runs off*. Avant : le même refus à 0,1 et 0,2 mm, *runs off* de 0,5 à 2 mm.

Le nez rond sur un plan (`round_nosed_blade_on_a_plane`, ρ 0,2 mm, r 0,5 / 1 / 2 mm, échelles
10⁻³, 1, 10³) : construit (déjà sur la base, au premier essai), volume ôté contre Pappus à
1,2·10⁻¹³ près, relu STEP aux échelles 1 et 10³.

Le substitut B-spline (nez d'ellipse de 0,42 mm, cassures de 9 et 12°, `nosed_plate`) : construit
au premier essai aux trois échelles (déjà sur la base), contacts tangents. Il ne passe pas par le
second essai : sa mesure est celle du § 9.8, dans `arcs_round_a_nose_of_b_spline` (§ 10.5,
§ 10.7).

Rayon variable sur le morceau de rotor : une loi constante (0,5 mm aux deux bouts) passe de *runs
off* à construite ; les lois réellement variables (0,5 → 0,8, 0,8 → 0,5 mm) restent refusées comme
sur la base (*cannot be followed*, *cannot be approximated within angular_tol*).

La selle à `angular_tol` 10⁻⁶ : pire sinus de la normale aux contacts 3,2·10⁻⁷ (cercle) et
4,4·10⁻⁷ (conique) à r 0,005, 3,5·10⁻⁷ et 4,3·10⁻⁷ à r 0,15 ; en travers de l'arc, contre le rayon
de la boule exacte, 3,0·10⁻⁷ (20 001 stations, sonde indépendante de `skinned`).
La revue de `feb1ba7` l'a aussi construite à 3·10⁻⁷ et 10⁻⁷, de r 0,005 à 0,3, aux échelles 10⁻³,
1 et 10³ (sinus ≤ 1,8·10⁻⁷ et 4,8·10⁻⁸, contrôle indépendant) ; le test la tient à r 0,005 pour
10⁻⁶, 3·10⁻⁷ et 10⁻⁷ (6,9 s).

### 10.5 Limites relevées, non corrigées ici

- **Les arcs entre le congé du nez et les pièces de coin du substitut** : pas un pli, la lecture
  par projection près du point du coin (§ 9.8, mécanisme identifié). L'arête de l'arc est l'iso de
  bout du congé du nez, une B-spline à 1,6·10⁻¹¹ de la boule exacte ; près du côté du coin réduit à
  un point, le coin ne bouge le long de v que comme r (1 − u)², et un point de l'arête projeté sur
  lui atterrit à Δv ≈ d / (r (1 − u)²) de sa section de bout : la normale lue là s'écarte comme
  1 / (1 − u)² (6,3·10⁻⁴ à 0,995 de l'arc, 1,6·10⁻² à 0,999, 7·10⁻² à 0,9995, à 0,5 mm). Aux
  pcourbes, les faces sont tangentes jusqu'au bout : ≤ 4,1·10⁻⁶ à 0,5 mm, 1,0·10⁻⁶ à 1 mm,
  1,3·10⁻⁶ à 2 mm, aux échelles 10⁻³, 1 et 10³, avec FMA comme sans. La projection ne passe `angular_tol` qu'à moins de
  0,047 r, 0,017 r et 0,0099 r du bout (24, 17 et 20 µm), aux trois échelles. Ce n'est pas un
  écart de couture (celui des faces données vaut 1,15·10⁻⁶ à l'échelle 1, 3,2·10⁻⁶ à 10³, sans
  suivre la cassure). Les triangles repliés du maillage des pièces de coin viennent de la même
  lanière : tous sur les pièces de coin, à moins de 0,043 r du point à 0,5 mm (130 685 à 136 864
  sur 8·10⁵ triangles, dont 799 894 sur les coins à l'échelle 10³ : le maillage s'y raffine, contre environ 930
  à 1 mm) et à moins d'une maille (0,06 r) à 1 et 2 mm, où 40 des 86 et des 102 triangles des
  pièces de coin sont repliés, près de la moitié. Un pli du maillage, pas de la surface (§ 9.8 : la
  normale aux pcourbes tient jusqu'au bout). Antérieur à cette PR, identique sur la base `10d23f3`. Le test
  `arcs_round_a_nose_of_b_spline` tient le raccord aux pcourbes sous `angular_tol`, la projection
  au-delà de 0,1 r du bout et les plis du maillage sur les coins à moins de 0,1 r de leur point,
  aux trois échelles. Décision du § 9.8 : la tangence lue aux pcourbes, pas de correctif ni de
  refus ici ; la section de bout du coin bâtie sur l'iso du congé, dans une PR à part, ramènerait
  la portée à environ 3·10⁻³ fois la longueur actuelle.
- **Le maillage du morceau de rotor** a des triangles repliés contre les faces qui le découpent dans
  le secteur (3 à 13, comme à 0,2 mm) ; son volume n'est pas connu à mieux que 5·10⁻¹¹ (maillage et
  `signed_volume` du morceau donné écartés d'autant), plus que le volume ôté à 0,1 mm : le volume
  n'y est pas contrôlé, seulement son signe.
- **Relecture STEP à l'échelle 10⁻³** des pièces construites à la main : limite du lecteur (déjà
  notée), non relue dans les tests à cette échelle. Mesuré par la revue de `2775acc` sur le nez
  B-spline : relu à 0,5 mm, refusé à 1 mm (*a loop does not reach the parameter of the seam*, la
  coque rendue, non le solide) ; à 10³, 16 faces relues sur 16 aux trois rayons.
- **Pas de substitut sur moyeu courbe** (décision 3) : un nez étroit en B-spline sur moyeu de
  révolution n'est pas mesuré ; seul le morceau de rotor l'est.
- **Rayon variable** : (ii) seul ; une loi réellement variable sur le morceau de rotor reste
  refusée pour d'autres motifs.

### 10.6 Points validés, et décisions des 7 et 8 décembre 2026

Les points 1, 2 et 5 sont validés le 8 décembre 2026 ; les points 3 et 4 sont tranchés.

1. **La garantie du second essai de la peau** : le contrôle de `skinned` est le même ; un congé
   accepté à l'ordre 2 respecte les tolérances aux points contrôlés, pas entre eux (comme au premier
   essai). D'accord ? *Validé le 8 décembre 2026 : oui.*
2. **Les nombres nommés au § 10.3** (5 lignes, `reach` / 64, 4096 pas, demi-tour de la normale, 8
   pas de rayon, résidu 10⁻¹² (1 + |e| + r)) : pas des tolérances, mais des bornes de recherche. À
   valider comme tels. *Validé le 8 décembre 2026 : oui, des bornes de recherche.*
3. **La cassure aux arcs du morceau de rotor** (1,3·10⁻³ à 0,5 mm) : acceptée par le critère de la
   PR 3 (écart de couture sur r). *Validé (7 et 8 décembre 2026) : gardée.* Ce cas diffère du refus
   du § 9.5, point 6 (l'aube rectangulaire à 0,1 mm, 2,5·10⁻⁵ aux arcs, corrigée) : là, le modèle
   donné était exact et la cassure venait du congé, livré hors de la tolérance annoncée. Ici, elle
   vient du modèle donné. Mesuré (revue de `2775acc`, sonde de 4 000 points par arc) : sur l'arête
   vive bord d'attaque / flanc 1, les pcourbes des deux faces de l'aube données sont écartées de
   7,1·10⁻⁷ (tolérance de l'arête 1,9·10⁻⁶) ; la cassure de l'arc de ce coin vaut l'écart des points
   des pcourbes sur r (6,55·10⁻⁷ / 5·10⁻⁴ = 1,31·10⁻³ à 0,5 mm ; 5,96·10⁻⁷ / 10⁻³ à 1 mm), et court
   sur tout l'arc (8,4·10⁻⁴ à mi-arc, 1,25·10⁻³ à 0,9, 1,31·10⁻³ au bout, à 0,5 mm), la même aux
   pcourbes et par projection (§ 10.4). Sur l'autre arête vive, écartée de 1,5·10⁻⁹, l'arc est à
   3,9·10⁻⁶. Le congé tel qu'il est bâti (chaque boule tangente à sa face) ne fait pas mieux ;
   reporter l'écart en position plutôt qu'en angle (une face tangente à l'autre, écartée de g sous la
   tolérance de l'arête, l'idée de la section de bout bâtie sur l'iso du congé du § 9.8) serait une
   autre construction, non essayée.
4. **Les arcs du substitut (§ 10.5, premier point)** : *tranché par le § 9.8 (7 et 8 décembre
   2026)* : pas un pli, la lecture par projection près du point du coin ; la tangence est lue aux
   pcourbes, tenue jusqu'au bout. Rien à corriger dans cette PR ; la section de bout du coin bâtie
   sur l'iso du congé, si la lecture par projection doit tenir plus près du bout, dans une PR à
   part.
5. **Le volume du morceau de rotor** non contrôlé (signe seulement) : suffisant, le cas exact (nez
   rond, Pappus à 10⁻¹³) portant la mesure du volume ? *Validé le 8 décembre 2026 : oui.*

### 10.7 Tests

- `tests/tests_brep_fillet_narrow_face.cpp` (nouveau) : `skin_of_a_centre_line_run_unevenly_near_its_end`
  (le flanc : plan et cylindre, stations en 3 (e^(l s) − 1) / (e^l − 1), l 15 et 20, r 10⁻³ et
  10⁻⁴ ; échoue sans le second essai) ; `leading_edge_of_a_rotor` (cassure aux arcs lue par
  projection et aux pcourbes) ; `round_nosed_blade_on_a_plane`.
- `tests_brep_fillet_sharp_corner.arcs_round_a_nose_of_b_spline` (PR 3) : le substitut B-spline,
  dont cette PR avait un double (`narrow_bspline_nose`, même montage que `nosed_plate`, retiré),
  essayé aussi à l'échelle 10⁻³, relu STEP aux échelles 1 et 10³ ; les plis du maillage comptés et placés (tous sur les coins, à
  moins de 0,1 r de leur point).
- `tests_brep_fillet.normal_of_a_small_fillet_checked` : la selle à 10⁻⁶, 3·10⁻⁷ et 10⁻⁷ construite,
  normale mesurée le long des contacts (2001 points) et en travers de l'arc, et donnée.
- `tests_brep_fillet_support.leading_edge_continued_below_its_root` : la géométrie construite, le
  congé de l'arête seule refusé *a blend wider than a face at an end of its edge*.
- `tests_brep_fillet_sharp_corner.leading_edge_of_a_rotor` : le refus essayé à 2 mm (et non plus 0,5).
- Python : `fillets.py` (la selle à 10⁻⁶, normale mesurée), `blade_root.py` (`[narrow_nose]`, rendu
  `fi_blade_root_narrow.png`).
