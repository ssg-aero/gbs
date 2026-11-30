# Palier 8 — PR 5 : congé tritangent en boucle, la couture d'un côté déplacée

| | |
|---|---|
| PR | branche `feat/brep-full-round-seam` (sur master 774653b) |
| Document de référence | [brep_palier8_face_blends.md](brep_palier8_face_blends.md), § 3.5 et § 9 ; note de la PR 4, [brep8_pr04_full_round_loops.md](brep8_pr04_full_round_loops.md), § 9, point 4 (voie A) |
| Fichiers | `gbs-brep/full_round.h` (`SeamMove`, `moved_surface`, `move_seam`), `tests/tests_brep_full_round.cpp`, `gbs-occt/tests/tests_brep2_occt.cpp`, `docs/sources/design/brep_palier8_face_blends.md` (bilan), `News.md`, cette note |
| Statut | Validé (§ 9, 29 nov. 2026) ; revues de code de 44e4d31, de8ebcc et a93783a traitées (§ 10) |

## 1. Objectif

Construire le congé tritangent d'une boucle dont les deux côtés sont fermés et
dont les contacts croisent leurs coutures à des stations différentes :
l'extrémité d'un tube dont les parois ont leurs coutures tournées l'une par
rapport à l'autre, courant en géométrie importée. La PR 4 le refusait (« the
sides close across seams that the contacts cross at different stations of the
loop ») : la boucle n'a qu'un sommet, et chaque couture croisée en demande un.
Voie A de la note de la PR 4 (validée le 28 nov. 2026, environ 7 h) : la
couture d'un côté déplacée sur la copie, `blend.h` inchangé. Aucun changement
d'API.

## 2. Démarche

### 2.1 Le plan, dans la géométrie

`full_round_detail::geometry` relève, comme dans la PR 4, la station où le
contact de chaque côté fermé croise sa couture. Quand elles diffèrent (deux
stations dont les contacts sur un côté sont à plus de la tolérance l'un de
l'autre ; plus près, les coutures sont alignées à la tolérance près et suivent
le chemin de la PR 4) et qu'un plan lui est demandé (`SeamMove`, depuis
`fillet_full_round`) :

- la boucle part de la station où le contact de F₁ croise sa couture (au sommet
  du guide pour une paroi extrudée ou de révolution) ;
- la couture de F₂ est à déplacer au paramètre u₀ qu'y a son contact, dans la
  direction où il se ferme ; recalée sur un nœud de F₂ (ou sa couture) à moins
  de 10⁻⁸ de la période et de tol / 2 dans l'espace (§ 10) ;
- le contact sur F₂ est donné dans les paramètres de F₂ une fois déplacée,
  `[u₀, u₀ + période]`, sa plus petite extrémité en u₀ (il parcourt la
  période dans un sens ou dans l'autre).

Sans plan (`full_round_geometry`, la géométrie seule, sans copie où déplacer la
couture), le refus de la PR 4 reste.

### 2.2 La surface déplacée

`moved_surface` : une primitive sur un autre tour de sa boîte (`with_box`) ;
une B-spline fermée en u sans être périodique coupée en u₀ (`split_u`), ses deux
morceaux recollés dans l'autre ordre (`join`), le premier décalé d'une période :
mêmes points aux mêmes paramètres modulo la période, exacte. Ses nœuds
extrêmes posés exactement sur u₀ et u₀ + période (`join` additionne les
étendues, à quelques unités du dernier rang près, et un contact sur la couture
s'évaluerait hors des bornes). Une B-spline fermée en v : transposée, déplacée
en u, transposée de nouveau.

### 2.3 Le côté rebâti sur la copie

`move_seam`, avant que M soit réduite à son guide :

1. le côté doit être une bande entre son arête avec M et une autre arête fermée,
   jointes par sa couture (un fil : ces deux arêtes et la couture deux fois) ;
   sinon refusé (§ 4) ;
2. l'arête avec M remplacée par la même arête fermée partant de là où la
   nouvelle couture la rencontre, sur une courbe temporaire (`LoopCurve`) :
   l'arête disparaît quand M est réduite (elle est remplacée par le guide) ;
3. l'autre arête fermée repartant de là (`restarted`) : sa courbe coupée en ce
   point et ses deux morceaux recollés dans l'autre ordre, paramétrée sur
   `[t, t + période]`, exacte (une B-spline ; une ellipse sur le tour qui part de
   t ; une courbe sur surface, sa courbe 2D ainsi, sur la surface déplacée si
   c'était celle du côté) ; ses pcourbes dans son autre face de même (une
   pcourbe qui traverse la couture d'une surface fermée décalée d'une période) ;
   son sommet déplacé sur la nouvelle couture : une arête, un sommet, comme
   avant. Si ce sommet finit une autre arête du solide que l'ancienne couture
   (la couture d'une autre face fermée : une paroi en deux bandes empilées),
   il reste, et l'arête est coupée à la nouvelle couture (`split_edge`, dans
   ses deux faces) ;
4. la nouvelle couture : le segment en u₀ sur la surface déplacée, une
   `CurveOnSurface` (sa pcourbe extraite exactement) ;
5. le côté rebâti sur la surface déplacée (`make_wire_ordered`, les co-arêtes
   dans les mêmes sens ; `make_face_use`, ses pcourbes projetées), à sa place
   dans la coque, son orientation composée avec celle de l'ancien côté.

Le congé suit alors le chemin des coutures alignées de la PR 4.

## 3. Écarts

- **Pcourbes du côté déplacé reprojetées**, donc non exactes : `make_face_use`
  projette les pcourbes de ses arêtes sur la surface déplacée (la nouvelle
  couture, exacte, mise à part). Écart mesuré sur le résultat (la plus grande
  distance entre une pcourbe sur sa surface et son arête, 200 points par
  co-arête, toutes les faces) : 2,1·10⁻⁸ (tube carré), 9,1·10⁻⁸ (tube rond aux
  parois B-splines), 1,8·10⁻⁶ (paroi intérieure cylindrique) — les mêmes que
  pour les coutures alignées ; les tolérances d'arêtes ne changent pas (10⁻⁶ ;
  1,8·10⁻⁶ avec le cylindre, alignées ou non).
- **Couture déplacée dans le résultat** : le côté déplacé a sa couture en u₀ ;
  son autre arête fermée (le fond d'un tube) repart de la nouvelle couture, sa
  courbe et ses pcourbes reparamétrées, exactes, son sommet sur la nouvelle
  couture : les mêmes nombres d'arêtes et de sommets qu'avec les coutures
  alignées (le tube carré : 7 arêtes et 4 sommets ; revue de code, § 10). Une
  paroi en deux bandes empilées dont la bande voisine se ferme par une couture
  à ce sommet : l'arête entre les bandes coupée à la nouvelle couture, un
  sommet de plus.
- **Refus maintenu** quand l'autre bord du côté n'est pas une seule arête
  fermée (§ 4), pour une B-spline qui ne se ferme pas sur ses bornes, une
  surface ni primitive ni B-spline, une autre arête fermée sur une courbe qui ne
  sait pas repartir d'ailleurs (ni B-spline, ni ellipse, ni courbe sur surface
  d'une B-spline ou d'une primitive). Le premier est un garde-fou : la période
  d'une B-spline vient de l'étendue de ses bornes (`periods_of`), il ne peut pas
  être atteint. Les deux autres sont vérifiés par sonde à la revue (une
  `OffsetSurface`, un fond en `CurveTrimmed`), pas par un test.
- **La géométrie seule** (`full_round_geometry`) refuse toujours ces coutures
  (§ 2.1).
- La pcourbe du guide sur F₂ après la réduction de M (`guide_on_other`) ramène
  le paramètre dans sa période sans décaler les (u, v) d'une période : elle est
  fausse au bout de la boucle quand la couture de F₂ n'est pas au sommet du
  guide. Sans effet : cette bande de F₂ est ôtée par la coupe le long du contact.
  Non corrigé ici.

## 4. Refus

« a side whose seam would move is not a band between its edge with the middle
face and one other closed edge (not handled): align the seams of the sides » :
un côté à plusieurs fils, ou dont l'autre bord est coupé en plusieurs arêtes.
La couture déplacée est toujours celle de F₂, et le refus nomme cette face ;
quand F₁ est une bande (`band_edges`, les conditions mêmes de `move_seam`), le
message conseille d'abord de donner ce côté en premier : « give this side first
(the seam of the other is then the one moved), or align the seams of the
sides » (§ 9, point 6). Testé (le fond de la paroi intérieure coupé en deux ; la
paroi intérieure du haut d'un tube en deux bandes, dont l'arête entre les
bandes est coupée par la fusion ; les deux parois du haut coupées, aucun côté
une bande, le seul conseil d'aligner), le modèle inchangé.

## 5. Ce qui ne change pas

`blend.h`, `fillet.h` hors `fillet_detail::into_face` (§ 10), `face_blend.h`, l'API, les bindings Python et la
galerie (aucune API visible ne change). Les cas de la PR 4 et du correctif de
l'ordre des côtés (#258) restent verts, sans changement de tolérance.

## 6. Tests

`tests_brep_full_round` : 54 cas (42 avant la PR), 10 348 assertions.

| Cas | Attendu | Mesuré |
|---|---|---|
| bout de tube, parois B-splines (carré à coins 0,4 / 0,1 ; rond 1 / 0,7) ou paroi intérieure cylindrique, coutures alignées ou tournées, deux ordres (`tube_seams`) | 16 construits ; valides, les faces du solide donné ; le rond par Pappus | coutures tournées (refusées par la PR 4) : construites ; rond à 10⁻⁸ (2·10⁻⁷ avec le cylindre, son intégration) |
| les mêmes : écart des pcourbes, tolérances | écart sous les tolérances | les mêmes valeurs alignées ou déplacées (§ 3) |
| les mêmes : arêtes et sommets | ceux des coutures alignées, une arête de plus que le solide donné | vérifié (le carré : 7 et 4) |
| la paroi intérieure dont le fond est coupé en deux (`tube_seam_not_moved`) | refus nommé, modèle inchangé | vérifié |
| tube rond, coutures à 10⁻⁷ rad (`tube_seams_within_tolerance`) | le chemin des coutures alignées : 7 arêtes, 4 sommets, aucune arête courte | vérifié (plus courte > 0,1) |
| les deux bouts du tube arrondis (`tube_rounded_at_both_ends`) : carré, rond à un quart de tour (la couture déplacée sur un nœud de l'autre paroi) et à 0,3 rad (entre deux), chaque bout depuis l'une ou l'autre paroi | 12 construits, valides ; deux arêtes de plus, mêmes sommets ; le rond par Pappus, ses deux tores | vérifiés, à 10⁻⁸ |
| tube rond, nœuds des parois décalés (0 et 0,3 ; 1 et 2) ou coutures face à face (0,3 et 0,3 + π), deux guides (`tube_seams_off_the_knots`) | valides, le tore gardé, Pappus | à 10⁻¹⁵ |
| paroi intérieure fermée en v (surface transposée, pcourbes échangées ; `tube_seam_moved_in_v`) | construit, valide, Pappus ; la couture déplacée en v quand elle est F₂ | vérifiés, à 10⁻⁸ |
| paroi intérieure carrée à coins vifs, coutures écartées ou alignées (`tube_with_a_sharp_inner_wall`) | refus « no ball », modèle inchangé | vérifié |
| tube en deux bandes empilées (bande du dessous cylindrique ou B-spline, deux ordres de fusion ; `tube_in_two_bands`) : paroi intérieure d'abord | le haut construit (l'arête entre les bandes coupée), puis le bas ; valides, Pappus | vérifiés, à 3·10⁻¹⁵ |
| les mêmes, paroi extérieure d'abord | refus « not a band » nommant la paroi intérieure (F₂) et conseillant de la donner en premier, modèle inchangé | vérifié |
| le haut du tube en deux bandes, les deux parois coupées entre les bandes (`tube_in_two_bands_neither_a_band`), deux ordres | refus « not a band » conseillant seulement d'aligner les coutures, F₂ nommée, modèle inchangé | vérifié |
| `into_face` sur un cylindre partiel de rayon 1, 1 000, 10 000 (`into_face_on_a_partial_face_of_large_radius`) | un point au-delà de la boîte : dehors au-delà de tol dans l'espace, sur le bord en deçà | vérifié |
| les mêmes, cylindre complet de rayon 1 000, 10 000, un point de 2·10⁻⁹ à 5·10⁻⁹ rad au-delà de l'un ou l'autre bout de la boîte ; tore complet de rayon mineur 1 000, de même en u et en v | dedans (de l'autre côté de la couture), avec ou sans la surface | vérifié |
| les mêmes, cylindre de rayon 1 000 ou 10 000 sauf une fente de 3·10⁻⁹ ou 6·10⁻⁹ rad (3·10⁻⁶ à 3·10⁻⁵ dans l'espace), un point au milieu de la fente | dehors (une face partielle) | vérifié |
| bloc dont le dessus est un cylindre partiel de rayon 1 000, finissant 3·10⁻⁶ et 5·10⁻⁶ avant le contact d'un congé de 0,1 (`fillet_off_a_partial_face_of_large_radius`) | refus « a contact runs off its face », modèle inchangé | vérifié (avec la règle de a93783a : refus « a contact meets the face at an end of its edge ») |
| couture à δ d'un nœud de F₂, δ de ±10⁻¹³ à 10⁻⁸ et ±10⁻⁶, deux guides (`tube_seam_near_a_knot`) | construits, valides, 7 arêtes et 4 sommets, Pappus à 10⁻⁸ | vérifiés (écart 8·10⁻¹⁰ au plus, à 10⁻⁸) |
| le même tube 1 000 fois plus grand, tol par défaut (10⁻⁶), δ = 2·10⁻⁹ et 5·10⁻⁹, deux guides (`tube_seam_near_a_knot_at_large_scale`) | construits, valides, 7 arêtes et 4 sommets, Pappus à 10⁻¹⁰ en relatif | vérifiés (10⁻¹³ au plus) |
| `full_round_geometry` sur des coutures tournées | refus de la PR 4 | vérifié |
| un seul côté fermé (disque, gorge), couture inclinée, coutures alignées | inchangés | inchangés |

OCCT (`tests_brep2_occt.full_round_loops`) : le bout d'un tube aux parois
B-splines dont les coutures sont tournées d'un quart de tour, contre l'anneau du
tube jusqu'aux centres fusionné avec le tore : volume à 10⁻⁸, moins de faces
pour gbs (OCCT garde son tore en deux faces).

## 7. Illustration

Note d'illustration (montrée à la validation, hors du dépôt) : le tube aux
parois B-splines et le tube à paroi intérieure cylindrique, avant et après, les
coutures en vert.

## 8. Estimation

| Partie | Heures |
|---|---|
| surface déplacée (primitive, B-spline) | 1 |
| le côté rebâti sur la copie | 2 |
| plan dans la géométrie, intégration | 1,5 |
| tests, OCCT | 1,5 |
| note, illustration | 1 |
| **Total** | **7** |

## 9. Points validés

Validés le 29 nov. 2026 : les points 1 à 5 selon les recommandations ; le point 6
comme recommandé, le refus gardé avec son conseil, le déplacement de la couture
de F₁ seulement si le cas se présente.

1. **La voie A** : la couture de F₂ déplacée sur la copie, la boucle partant
   de la station de F₁. *Recommandé* : `blend.h` inchangé, le cas du tube
   importé construit.
2. **Les pcourbes du côté déplacé reprojetées** (§ 3), écart mesuré identique
   aux coutures alignées. *Recommandé.*
3. **L'autre arête fermée repartant de la nouvelle couture** (§ 2.3, § 3) : sa
   courbe et ses pcourbes reparamétrées, exactes ; les nombres d'arêtes et de
   sommets des coutures alignées. *Recommandé* (revue de code, § 10 ; la coupe en
   deux arêtes de 44e4d31 abandonnée).
4. **Le refus maintenu** pour un côté qui n'est pas une bande entre deux arêtes
   fermées (§ 4). *Recommandé* : cas rare ; il demanderait de recoller plusieurs
   arêtes.
5. **La géométrie seule refuse toujours** (§ 2.1). *Recommandé* : sans copie,
   pas de couture à déplacer ; ses contacts ne s'exprimeraient pas dans les
   paramètres de la face donnée.
6. **Le refus selon l'ordre des côtés** : seule la couture de F₂
   est déplacée. Quand F₂ n'est pas une bande et que F₁ en est une (le haut
   d'un tube en deux bandes, paroi extérieure d'abord : l'arête entre les
   bandes de la paroi intérieure coupée par la fusion), le congé est refusé
   alors que l'autre ordre le construit ; le message, qui nomme F₂, conseille
   de donner ce côté-là en premier (la couture de F₁ est alors celle qui
   bouge), seulement si F₁ est une bande, d'aligner les coutures sinon
   (testé). Déplacer dans ce cas la couture de F₁ (la
   boucle partant de la traversée de F₂ ; `move_seam` prend déjà le côté en
   paramètre, le plan de `geometry` est à faire dans les deux sens, plus les
   tests) : environ 2 h. *Recommandé* : le refus avec ce conseil pour cette PR,
   le déplacement de F₁ à part si le cas se présente.

## 10. Revue de code de 44e4d31

Aucun bloquant, un important, deux mineurs ; chacun corrigé avec son test. Les
essais de ces tests ont montré quatre défauts de plus, corrigés aussi.

| Point | Correction | Test |
|---|---|---|
| **Important** : l'autre arête fermée coupée (`split_edge`), une arête et un sommet de plus ; un écart des coutures sous la tolérance aurait laissé une arête de 10⁻⁷ | l'arête repart de la nouvelle couture (`restarted`, § 2.3) ; les coutures sont dites écartées seulement si les contacts de deux stations sur un côté sont à plus de la tolérance (§ 2.1) | `tube_seams` : une arête de plus que le solide donné, les mêmes sommets (le carré 7 et 4) ; `tube_seams_within_tolerance` (10⁻⁷ rad : 7 et 4, aucune arête courte) ; `tube_rounded_at_both_ends` |
| Mineur : la géométrie calculée deux fois | calculée une fois, reprise quand les options du second calcul sont les mêmes | les cas existants |
| Mineur : côté fermé en v, couture sur un nœud, sur une arête vive | fermé en v : transposé (§ 2.2) ; nœud : construit ; arête vive : refus | `tube_seam_moved_in_v` ; `tube_rounded_at_both_ends` (carré, rond à un quart de tour) ; `tube_with_a_sharp_inner_wall` |
| Trouvé : nœuds extrêmes de la courbe repartie et de la surface déplacée à quelques unités du dernier rang de leurs bornes (une évaluation au bout lève) | posés exactement (§ 2.2, `restarted`) | `tube_rounded_at_both_ends` |
| Trouvé : les contrôles de vrille, de vitesse et de courbure du guide évaluaient à u ± h au-delà des bornes près d'un bout ; celui de la vitesse d'une surface au-delà d'un nœud sur sa borne | modulo la période autour d'une boucle ou d'une face fermée, d'un seul côté sinon | `tube_rounded_at_both_ends` (les quatre ordres) |
| Trouvé : la tangente du guide bornée à 10⁻⁹ de ses bouts même autour d'une boucle : le plan de la station de départ penché de 6·10⁻⁹ rad, ses contacts à 10⁻⁹ des coutures, la couture déplacée à 10⁻⁹ d'un nœud (un intervalle de 10⁻⁹ au bout de la surface, où Gauss-Newton calait au second bout) | autour d'une boucle, la tangente à ses bouts aussi | `tube_rounded_at_both_ends` (u₀ exactement sur le nœud) |
| Trouvé : le départ d'une station pris sur l'autre bord du tube quand le milieu du guide fait face au sommet de l'autre arête (coutures face à face : refus « no ball ») | un point de l'autre arête dans le plan aux arrondis près compte comme une traversée | `tube_seams_off_the_knots` (0,3 et 0,3 + π) |
| Trouvé : nœuds des parois décalés, le tore perdu pour une peau (volume à 9·10⁻⁷) : la couture de F₂, un raccord de son cercle, croisée dans la boucle sans y couper la pcourbe du contact | la couture d'un côté fermé ajoutée aux nœuds où une coupe est cherchée | `tube_seams_off_the_knots` (tore gardé, Pappus à 10⁻¹⁵) |

### Suivi de revue (de8ebcc)

| Point | Correction | Test |
|---|---|---|
| **Important** : l'arête qui repart prend un nouveau sommet ; une autre face fermée dont la couture finit à l'ancien (paroi en deux bandes empilées) n'était pas corrigée : refus « wire not chained » (bande cylindrique), exception interne (deux B-splines) où 44e4d31 construisait | ce cas seul : l'ancien sommet gardé, l'arête coupée à la nouvelle couture comme en 44e4d31 (§ 2.3) ; ailleurs, l'arête repart (pas d'arête courte : le chemin aligné sous la tolérance) | `tube_in_two_bands` : les deux sondes de la revue, les deux ordres de fusion, puis le second bout |
| Mineur : couture juste après un nœud refusée de 10⁻¹³ à 5·10⁻⁹ (trois messages) | u₀ recalé sur le nœud de F₂ (ou sa couture) à moins de 10⁻⁸ de la période et de tol / 2 dans l'espace, les pôles de la pcourbe du contact qui en dépassent d'autant ramenés sur les bornes (§ 2.1). Et `into_face` (`fillet.h`) ramène sur la boîte un paramètre à moins de 10⁻⁹ d'une période au-delà : la pcourbe du contact passant par l'ancienne couture à une station, 10⁻¹¹ au-delà de la boîte, y était classée dehors (« a contact runs off its face ») | `tube_seam_near_a_knot` (13 valeurs de δ, deux guides) |
| Mineur : refus « does not close over its bounds » inatteignable pour une B-spline | dit dans la note : un garde-fou (§ 3) | sans objet |
| Mineur : la reprise de la géométrie ne comparait pas `o.intersect` | comparé, champ à champ (la géométrie ne lit pas d'autre option) | sans effet observable : `blend` ne change que `extension` ; les cas existants |

Dans la plage recalée (une couture à moins de 10⁻⁸ de la période d'un nœud,
jusqu'à environ 6·10⁻⁸ en paramètre sur le tube), le congé n'est plus exact à
l'arrondi près : le contact est ramené de δ sur la couture, l'écart de volume
croît comme δ (7,6·10⁻¹¹ à δ = 10⁻⁹, 1,5·10⁻⁹ au plus, à 2·10⁻⁸), très en deçà
de la tolérance ; au-delà, sans recalage, il revient à 10⁻¹⁵.

### Relecture de a93783a

| Point | Correction | Test |
|---|---|---|
| Mineur : `into_face` ramenait sur la boîte tout point à moins de 10⁻⁹ d'une période au-delà, sur une face périodique partielle aussi : sur un cylindre de rayon 1 000 (10 000), un contact sorti de 5·10⁻⁶ (5·10⁻⁵) passait | le recalage, seulement pour `check_on_face`, limité aussi à tol dans l'espace (la vitesse de la surface au bord fois le pas) ; sans surface donnée, `into_face` ne recale pas (les autres appels, comme avant a93783a) | `into_face_on_a_partial_face_of_large_radius` (rayons 1, 1 000, 10 000 : dehors au-delà de tol, sur le bord en deçà) ; `tube_seam_near_a_knot` inchangé à l'échelle 1 seulement (la limite cassait le cas de la couture sur une face complète de grand rayon : relecture de a8861f9 ci-dessous) |
| Mineur : le refus « not a band » des bandes empilées, paroi extérieure d'abord, ne disait pas que l'autre ordre construit | message : « give the other side first (its seam is then the one moved), or align the seams of the sides » ; la limite au § 9, point 6 | `tube_in_two_bands` (le message) |
| Mineur : l'écart à l'exact dans la plage recalée | dit ci-dessus | `tube_seam_near_a_knot` (Pappus à 10⁻⁸) |

### Relecture de a8861f9

Deux importants, deux mineurs ; chacun corrigé avec son test, qui échoue sans
le correctif.

| Point | Cause, correction | Test |
|---|---|---|
| **Important** : sur une face fermée complète de grand rayon, un point à moins de 10⁻⁹ d'une période au-delà de la couture n'était plus ramené dès que R·δ dépasse tol (R > 160 à tol 10⁻⁶) : le tube de `tube_seam_near_a_knot` à l'échelle 1 000 (une pièce de 1 m en mm), tol par défaut, δ = 2·10⁻⁹ et 5·10⁻⁹, refusé « a contact runs off its face » dans les deux ordres | la limite dans l'espace de a8861f9, faite pour une face partielle, s'appliquait aussi à une boîte couvrant la période, où un point à lo − δ est sur la face, de l'autre côté de la couture (hi − δ). Une boîte couvrant la période (à 10⁻⁹ près ; et à tol près dans l'espace depuis la relecture de aa0bc79) : le point ramené par la période de ce côté-là, puis sur la boîte, sans condition d'espace ; la limite reste pour une boîte partielle. Le point est le même point de la surface quand la boîte couvre exactement la période ; sinon, il est ramené sur le bord à travers une fente qui tient dans tol (pas un recalage de δ sur le bord). Cela vaut aussi sans surface, donc pour l'appel de la balle sur la face du milieu (`full_round.h`, `geometry`) : voulu, un point à moins de 10⁻⁹ d'une période de la couture d'une face fermée complète y est sur la face (comme en a93783a ; une face partielle sans surface reste comme sur master) ; sans régression (suites des congés vertes) | `tube_seam_near_a_knot_at_large_scale` (S = 1 000, tol 10⁻⁶, δ = 2·10⁻⁹ et 5·10⁻⁹, deux ordres : construits, valides, Pappus) ; `into_face_on_a_partial_face_of_large_radius` (cylindre complet de rayon 1 000 et 10 000, un point au-delà de chaque bout : dedans, avec ou sans la surface). À a8861f9 : refusé, et dehors |
| **Important** : le conseil du refus « not a band » était inversé : il nomme F₂ (la couture déplacée est toujours la sienne) et disait « give the other side first (its seam is then the one moved) », soit l'ordre déjà donné | message : « give this side first (the seam of the other is then the one moved), or align the seams of the sides » | `tube_in_two_bands` (le texte, et la face nommée : la paroi intérieure, qui construit donnée en premier) |
| Mineur : le conseil de permuter donné sans savoir si l'autre côté est une bande ; aucun ne l'étant, deux refus se renvoyaient l'un à l'autre | `band_edges`, extrait des conditions de `move_seam` (qui s'en sert) ; le conseil de permuter seulement si F₁ en est une, sinon « align the seams of the sides » | `tube_in_two_bands_neither_a_band` (les deux parois du haut coupées par la fusion, deux ordres : le seul conseil d'aligner, F₂ nommée, modèle inchangé) |
| Mineur : la limite dans l'espace testée sur la fonction seule | un test de bout en bout sur un congé ordinaire (`fillet`, par `check_on_face`), la face partielle finissant juste avant le contact | `fillet_off_a_partial_face_of_large_radius` (rayon 1 000, congé de 0,1, le dessus finissant 3·10⁻⁶ et 5·10⁻⁶ avant le contact calculé en forme close : refus « a contact runs off its face », modèle inchangé ; avec la règle de a93783a, ramené, refus « a contact meets the face at an end of its edge ») |

### Relecture de aa0bc79

| Point | Cause, correction | Test |
|---|---|---|
| Mineur : une face partielle dont la fente fait moins de 10⁻⁹ d'une période était traitée comme complète : un point dans la fente ramené sur le bord sans limite d'espace (rayon 10 000, tol 10⁻⁶ : un point à 3·10⁻⁵ du bord compté sur la face) | le seuil « boîte complète » mesuré en paramètre seulement. La boîte est complète si sa fente tient dans 10⁻⁹ d'une période et, la surface donnée, aussi dans tol dans l'espace (la fente fois la plus grande vitesse de la surface aux deux bords) ; une fente plus large est une face partielle (la limite dans l'espace s'applique). Sans surface, la règle de aa0bc79 | `into_face_on_a_partial_face_of_large_radius` : cylindres de rayon 1 000 et 10 000 sauf une fente de 3·10⁻⁹ ou 6·10⁻⁹ rad, le point au milieu de la fente dehors (dedans à aa0bc79) ; un tore complet, en u et en v (la direction v n'était exercée par aucun test). Une fente dans tol n'a pas de corde (ses sommets confondus) : pas de cas |
