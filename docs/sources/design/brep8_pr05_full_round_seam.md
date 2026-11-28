# Palier 8 — PR 5 : congé tritangent en boucle, la couture d'un côté déplacée

| | |
|---|---|
| PR | branche `feat/brep-full-round-seam` (sur master 774653b) |
| Document de référence | [brep_palier8_face_blends.md](brep_palier8_face_blends.md), § 3.5 et § 9 ; note de la PR 4, [brep8_pr04_full_round_loops.md](brep8_pr04_full_round_loops.md), § 9, point 4 (voie A) |
| Fichiers | `gbs-brep/full_round.h` (`SeamMove`, `moved_surface`, `move_seam`), `tests/tests_brep_full_round.cpp`, `gbs-occt/tests/tests_brep2_occt.cpp`, `docs/sources/design/brep_palier8_face_blends.md` (bilan), `News.md`, cette note |
| Statut | À valider (§ 9) |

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
contact de chaque côté fermé croise sa couture. Quand elles diffèrent et qu'un
plan lui est demandé (`SeamMove`, depuis `fillet_full_round`) :

- la boucle part de la station où le contact de F₁ croise sa couture (au sommet
  du guide pour une paroi extrudée ou de révolution) ;
- la couture de F₂ est à déplacer au paramètre u₀ qu'y a son contact, dans la
  direction où il se ferme ;
- le contact sur F₂ est donné dans les paramètres de F₂ une fois déplacée,
  `[u₀, u₀ + période]`, sa plus petite extrémité en u₀ (il parcourt la
  période dans un sens ou dans l'autre).

Sans plan (`full_round_geometry`, la géométrie seule, sans copie où déplacer la
couture), le refus de la PR 4 reste.

### 2.2 La surface déplacée

`moved_surface` : une primitive sur un autre tour de sa boîte (`with_box`) ;
une B-spline fermée en u sans être périodique coupée en u₀ (`split_u`), ses deux
morceaux recollés dans l'autre ordre (`join`), le premier décalé d'une période :
mêmes points aux mêmes paramètres modulo la période, exacte.

### 2.3 Le côté rebâti sur la copie

`move_seam`, avant que M soit réduite à son guide :

1. le côté doit être une bande entre son arête avec M et une autre arête fermée,
   jointes par sa couture (un fil : ces deux arêtes et la couture deux fois) ;
   sinon refusé (§ 4) ;
2. l'arête avec M remplacée par la même arête fermée partant de là où la
   nouvelle couture la rencontre, sur une courbe temporaire (`LoopCurve`) :
   l'arête disparaît quand M est réduite (elle est remplacée par le guide) ;
3. l'autre arête fermée coupée là (`split_edge`, dans son autre face aussi) :
   deux arêtes, un sommet sur la nouvelle couture à côté de l'ancien.
   `join_edges` ne les recolle pas : il joint deux morceaux en leur sommet de
   coupe, pas par-dessus le départ d'une courbe fermée ;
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
- **Couture déplacée et sommet ajouté dans le résultat** : le côté déplacé a sa
  couture en u₀ ; son autre arête fermée (le fond d'un tube) est coupée en deux
  arêtes, un sommet sur la nouvelle couture à côté de l'ancien (le tube carré :
  8 arêtes et 5 sommets au lieu de 7 et 4 avec les coutures alignées), et ses
  pcourbes dans l'autre face sont celles de `split_edge`, exactes. Recoller les
  deux arêtes demanderait de reparamétrer la courbe et ses pcourbes à partir du
  nouveau sommet (§ 9, point 3).
- **Refus maintenu** quand l'autre bord du côté n'est pas une seule arête
  fermée (§ 4), et pour une B-spline dont la couture à déplacer n'est pas en u,
  ou une surface ni primitive ni B-spline.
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
Testé (le fond de la paroi intérieure coupé en deux), le modèle inchangé.

## 5. Ce qui ne change pas

`blend.h`, `fillet.h`, `face_blend.h`, l'API, les bindings Python et la
galerie (aucune API visible ne change). Les cas de la PR 4 et du correctif de
l'ordre des côtés (#258) restent verts, sans changement de tolérance.

## 6. Tests

`tests_brep_full_round` : 43 cas (42 avant), 9 805 assertions.

| Cas | Attendu | Mesuré |
|---|---|---|
| bout de tube, parois B-splines (carré à coins 0,4 / 0,1 ; rond 1 / 0,7) ou paroi intérieure cylindrique, coutures alignées ou tournées, deux ordres (`tube_seams`) | 16 construits ; valides, les faces du solide donné ; le rond par Pappus | coutures tournées (refusées par la PR 4) : construites ; rond à 10⁻⁸ (2·10⁻⁷ avec le cylindre, son intégration) |
| les mêmes : écart des pcourbes, tolérances | écart sous les tolérances | les mêmes valeurs alignées ou déplacées (§ 3) |
| la paroi intérieure dont le fond est coupé en deux (`tube_seam_not_moved`) | refus nommé, modèle inchangé | vérifié |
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

## 9. Points à valider

1. **La voie A** : la couture de F₂ déplacée sur la copie, la boucle partant
   de la station de F₁. *Recommandé* : `blend.h` inchangé, le cas du tube
   importé construit.
2. **Les pcourbes du côté déplacé reprojetées** (§ 3), écart mesuré identique
   aux coutures alignées. *Recommandé.*
3. **La couture déplacée, l'autre arête fermée coupée en deux** dans le
   résultat (§ 3) : un sommet de plus. *Recommandé* pour cette PR : la géométrie
   est la même et le solide valide ; recoller l'arête (sa courbe et ses pcourbes
   reparamétrées à partir du nouveau sommet, environ 2 h) se ferait à part si
   l'arête en deux gêne (export, comparaison).
4. **Le refus maintenu** pour un côté qui n'est pas une bande entre deux arêtes
   fermées (§ 4). *Recommandé* : cas rare ; il demanderait de recoller plusieurs
   arêtes.
5. **La géométrie seule refuse toujours** (§ 2.1). *Recommandé* : sans copie,
   pas de couture à déplacer ; ses contacts ne s'exprimeraient pas dans les
   paramètres de la face donnée.
