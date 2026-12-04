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
   autour de l'arête en restant sur le moyeu. Le rotor 37 et la troisième pièce construisent
   ensuite.

## 3. Décisions validées (4 déc. 2026)

1. Commencer par la PR 1 seule, testée sur le rotor 37. Oui.
2. Le pied se donne toujours par ses arêtes (`fillet`) : aucun appel nouveau, aucune casse d'API.
   Oui.
3. Pas de nouvelle tolérance angulaire : toute cassure au-delà d'`angular_tol` passera par la pièce
   de coin (PR 3). Oui.
4. Un seul critère de tangence pour `fillet` et `fillet_faces`, celui de la détection de chaîne
   (PR 2). Oui.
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

## 6. Points à valider (PR 1)

1. **Les contacts cherchés dans le support réduit.** Là où le prolongement se replie, un contact qui
   en aurait besoin est refusé « runs off its face » (`TooLarge`), et non plus `Curvature`.
   *Recommandé : oui.*
2. **12 bisections par côté.** Le prolongement est rendu à 2⁻¹² près de sa longueur. Ce n'est pas
   une tolérance : la boîte gardée est toujours une boîte où le décalage ne se replie pas, et elle
   contient toujours la boîte de la face dans le support, et la bande de l'arête (sinon rien n'est
   coupé). Les sorties de la relecture sont identiques à 4, 12 et 24 bisections. Ce coût n'existe
   que sur le chemin de refus de master.
   *Recommandé : oui.*
3. **Le fichier de test de 122 ko** dans `tests/in/` (le plus gros y fait 68 ko). Une pièce de
   substitution faite de zéro (bord d'attaque B-spline étroit, demi-cercle interpolé) ne reproduit
   pas le repli : il vient de la surface du rotor 37 prolongée sous le moyeu. *Recommandé : oui.*
4. **L'arrondi de 10⁻⁹ de la boîte** dans le test de la bande (§ 4) : ce n'est pas une tolérance de
   géométrie, seulement l'arrondi d'une pcurve posée sur le bord de sa face (le haut du cône).
   *Recommandé : oui.*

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

