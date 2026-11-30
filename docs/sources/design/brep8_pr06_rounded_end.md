# Palier 8 — PR 6 : congé tritangent, bout arrondi

| | |
|---|---|
| PR | branche `feat/brep-rounded-end` (sur master 1f75993) |
| Document de référence | [brep_palier8_face_blends.md](brep_palier8_face_blends.md), § 3.6 ; questions 15 à 17 validées le 25 nov. 2026, revues ici (§ 9) ; note de la PR 3, [brep8_pr03_full_round.md](brep8_pr03_full_round.md), § 9, point 11 |
| Fichiers | `gbs-brep/full_round.h` (`Setup::cap`, `Setup::end_face`, `cap_of`, `other_edge_at`, la détection dans `setup`), `gbs-brep/blend.h` (`EndKind::Cap`, `End::f3_edge`, `cap_at`, `cap_end`), `gbs-brep/fillet.h` (`BlendCap`, `EdgeBlend::caps`, la documentation de `FilletOptions::stop`), `python/gbsBindBrepOps.cpp`, `tests/tests_brep_full_round.cpp`, `tests/tests_brep_stop.cpp`, `gbs-occt/tests/tests_brep2_occt.cpp`, `python/tests/test_brep_ops.py`, `docs/sources/examples/gbs_examples.py` (galerie), `docs/sources/design/brep_palier8_face_blends.md` (§ 3.6, § 6, plan, bilan), `docs/sources/design/brep_cooperative_stop.md`, `News.md`, cette note |
| Statut | Conception validée le 30 nov. 2026 (§ 9) ; relectures de afecb90 et de 800f4cf, retours d'usage de la documentation traités (§ 10) |

## 1. Objectif

Construire le congé tritangent d'une face du milieu M qui finit sur une face de bout E
**tangente aux deux côtés**. C'est le bout arrondi d'une nervure en stade : E est un
demi-cylindre tangent aux flancs, ou un demi-cône quand les deux côtés ont la même dépouille.
C'est aussi le fond d'une rainure de clavette fraisée, le même bout côté concave. Le premier est
le bout de nervure le plus courant en pièce moulée, le second le cas d'usinage le plus courant.
Jusqu'ici, `setup` refusait le cas d'emblée (« an end face tangent to a side (the rounded end of a
rib): not handled »).

CATIA (« Tritangent Fillet ») et SolidWorks (« Full round fillet ») finissent alors le congé
par la sphère de la dernière boule. C'est le comportement attendu ; il n'a pas été vérifié,
faute d'accès à ces logiciels.

## 2. Démarche

### 2.1 Géométrie du bout

```
 vue de dessus (nervure en stade, bout en x*)

   F1 ───────────────────────────────● P1 ─╮
                                     │      ╲        E : demi-cylindre tangent
   congé (cylindre)          arc de  │ calotte ●     à F1 et F2 le long de leurs
   x < x*                   section  │      ╱        arêtes communes
   F2 ───────────────────────────────● P2 ─╯
                                     x*

 coupe y = 0

   z = zc + r ─── M (ôtée) ──────────────────╮  ← arête M ∩ E (ôtée avec M)
                congé                   .   │
                                     .  calotte : sphère de la dernière boule
   z = zc     ───────────────────C───────────● ← cercle de contact de la boule avec E
                F1, F2               x*     │    E au-dessus : ôtée ; en dessous : gardée
   ──────────────────────────────────────────┴── plaque
```

La **dernière boule** est celle de la station t* où le contact sur F₁ croise l'arête E ∩ F₁.
Son centre est sur l'axe de E. Elle touche F₁ en P₁, F₂ en P₂ (sur l'arête E ∩ F₂), M en P_M,
et **E le long d'un cercle** passant par P₁ et P₂.

Le congé s'arrête sur sa section en t*, l'arc de P₁ à P₂ par P_M. Au-delà, c'est la boule
elle-même : la **calotte**, morceau de sa sphère compris entre cet arc et l'arc de contact avec
E (de P₁ à P₂, du côté du bout). E est coupée le long de l'arc de contact : sa partie au-dessus
disparaît avec M, sa partie en dessous reste. Les arêtes E ∩ F₁ et E ∩ F₂ sont coupées en P₁ et
P₂.

Les deux bords de la calotte :
- **l'arc de section** est le cercle caractéristique de la boule en t* : un grand cercle quand
  le rayon est constant (nervure droite, avec ou sans dépouille), un petit cercle quand il varie
  (nervure qui se rétrécit, à pointe arrondie) ;
- **l'arc de contact** sur E est un grand cercle sur un cylindre. Sur un cône de dépouille α,
  c'est un petit cercle situé **au-dessus** du centre de r sin α.

Le document du palier (§ 3.6) disait « plus bas ». C'est faux : la normale sortante d'un flanc
à dépouille est (0, −cos α, sin α). Le § 3.6 est corrigé.

Sur une nervure droite, la calotte est un quart de sphère : un fuseau de 90° entre deux grands
cercles. Le volume ôté à chaque bout, sous la boule, au-dessus du cercle de contact et dans E,
vaut π r³ / 6 sans dépouille. Avec la dépouille α, il vaut **π r³ (1 − sin α)² / (6 (1 + sin α))** :
c'est la forme fermée de la demi-révolution, vérifiée par quadrature avant le code et par le
test `rounded_end_drafted` (1,5·10⁻¹⁰).

### 2.2 En quoi il diffère des bouts existants

| Bout (`blend_detail::EndKind`) | Le congé s'arrête sur | Face ajoutée | Face de bout |
|---|---|---|---|
| `Free` | la courbe congé ∩ F₃ | aucune | F₃ coupée le long de cette courbe |
| `Vanish` | un point | aucune | aucune |
| `Corner` | son arc par le centre de la sphère du coin | la sphère, bornée par les n arcs | aucune |
| `Lune` | son arc caractéristique | le fuseau de la boule entre deux congés | aucune |
| **`Cap`** (nouveau) | **son arc caractéristique en t*** | **la calotte, entre cet arc et l'arc de contact avec E** | **E coupée le long de l'arc de contact** |

`Cap` emprunte à `Lune` l'arc de section, la sphère et l'orientation de la face : `LuneFace`
oriente la calotte contre la face du congé, le long de leur arc commun. À `Free`, il emprunte la
coupe des deux arêtes voisines (`split_at`) et le remplacement, dans le contour de la face de
bout, du passage par le sommet (`replace_run`).

Ce n'est pas une fin libre. Couper le congé par E, tangente aux côtés, donnerait l'intersection
de deux cylindres de même rayon (deux ellipses qui se croisent) et une arête vive. De plus, le
contact rencontrerait E tangentiellement, ce qui pose mal le Gauss-Newton : c'était l'échec
d'avant cette PR.

### 2.3 API

Il n'y a ni nouvelle fonction ni nouvelle option. `fillet_full_round` construit le bout arrondi
de lui-même dès qu'une face de bout est tangente aux deux côtés. Un appel refusé jusqu'ici réussit
désormais ; un appel qui réussissait ne change pas, puisqu'une face de bout tangente était
toujours refusée.

Ajouts publics, non cassants : `BlendCap` (dans `fillet.h`) et `EdgeBlend::caps`, vide pour les
congés d'arête. `full_round_geometry` les remplit.

```cpp
template <std::floating_point T>
struct BlendCap
{
    T t{};                                       // the parameter of the blend at the last ball
    FaceId face;                                 // the end face it touches
    std::shared_ptr<SphericalSurface<T>> sphere; // the last ball (poles and seam off the cap)
    std::shared_ptr<Curve<T, 3>> arc;            // where it touches the end face, contact 0 to 1 over its bounds
    std::shared_ptr<Curve<T, 2>> on_face;        // its pcurve on the end face
    T deviation{};                               // largest distance of the arc from the end face
};
```

En Python, `EdgeBlend.caps` et la classe `BlendCap` (`t`, `face`, `sphere`, `arc`, `on_face`,
`deviation`) sont en lecture seule. La documentation de `brep.fillet_full_round` décrit le bout
arrondi.

### 2.4 Algorithme

**Détection** (`full_round_detail::setup`). Pour chaque bout de M (ses arêtes avec une face de
bout E), on mesure de combien E s'écarte de la tangence à F₁ et à F₂ aux sommets de M sur les guides
(`tangency`, le sinus de l'angle des normales), à comparer à `angular_tol`. Quatre cas :
- tangente aux deux côtés : c'est un bout arrondi (`Setup::cap`) ;
- tangente à un seul côté : refus ;
- presque tangente aux deux (sinus au-delà de `angular_tol`, sous 0,05, soit 3°, `nearly_tangent`) :
  fin libre ; si elle est refusée, le refus de ce bout est complété : le bout est nommé presque
  tangent et le conseil donné (§ 10) ;
- tangente à aucun : fin libre, comme avant.

Une face de bout rencontrée par M le long de **plusieurs arêtes** (l'arc d'un dessus coupé par un
sommet, un bout réunifié depuis deux faces) est acceptée : `collapse` ramenait déjà toutes ces
arêtes au sommet du guide. Plusieurs faces différentes au même bout restent refusées. Quand l'une
d'elles est tangente à un côté, le message est celui du bout arrondi en plusieurs faces.

**Dernière boule** (`full_round_detail::cap_of`, appelé après la surface et ses contrôles) :
1. **t\***. C'est le croisement du contact sur F₁ et de l'arête E ∩ F₁ (`crossing`, Gauss-Newton
   sur deux courbes, depuis le sommet du guide). Le paramètre trouvé sur l'arête doit être entre
   ses bornes, sinon l'arc sortirait de E. Sur la nervure en stade, t* est le sommet du guide.
   Sur un dessus en pente devant des bouts verticaux, il ne l'est pas (testé : 0,02 en deçà ou
   au-delà).
2. **La boule en t\***, résolue par la marche (`ball_of(raw(t*))`).
3. **Les contrôles**, lus sur la géométrie et non sur le type de E (§ 9, point 2) :
   - (a) P₂ est sur l'arête E ∩ F₂ à `tol` près (E coaxiale à la boule) ;
   - (b) le cercle de contact est sur E, et tangent à elle. On le construit par P₁ et P₂, tangent
     en P₁ à n × l'arête E ∩ F₁ : c'est un parallèle de E, l'arête en étant un méridien. Il est
     sur la sphère par construction. En 9 points de son arc du côté du bout, il doit être à `tol`
     de E, la normale de E le long du rayon de la boule à `angular_tol` près ;
   - (c) ces points sont dans E (`classify`).
4. **La calotte.** La sphère est repérée comme les fuseaux : x vers le milieu des deux arcs, z
   perpendiculaire à x et à P₁P₂. On contrôle que ses pôles et sa couture sont hors de la calotte
   (en deçà de 10⁻³ r de ses deux plans), sinon refus. L'arc de contact est un cercle exact
   (`EllipseCurve`). Sa pcourbe sur E vient de `project_pcurve` à tol / 10, jusqu'à 8 193
   échantillons : sur un demi-cylindre B-spline rationnel, le nœud C¹ du milieu de l'arc en
   demande plus que les 1 025 par défaut. Le résultat est rangé dans `EdgeBlend::caps`.

**Topologie** (`blend_detail::blend_on_copy`), sur la copie réduite. M y est ramenée à son guide,
et ses arêtes avec E à un sommet v de trois arêtes : le guide, E ∩ F₁ et E ∩ F₂.
- Le contrôle des bouts courts (prolongement × 2, 4, 8 quand un contact ne rencontre pas F₃)
  saute un bout portant une calotte (`cap_at`).
- Au choix des bouts, `cap_end` remplace `free_end`. Il prend la face de bout (`third_face`, qui
  doit être la face de la calotte), coupe les deux arêtes en P₁ et P₂ (`split_at`) et pose
  `end.tc = {t*, t*}`. Il construit ensuite l'arête de la section (pcourbes sur le congé et sur la
  sphère, `sphere_pcurve`) et l'arête de l'arc de contact (pcourbes sur E et sur la sphère, la
  seconde calculée sur [0, 1] puis remise sur les bornes de l'arc). Enfin, il ajoute la face de la
  calotte, bornée par ces deux arcs, rangée avec les fuseaux.
- Dans le contour de E, le passage par v (de P₁ à P₂) est remplacé par l'arc de contact
  (`replace_run`, comme la face d'une fin libre).

Le reste est inchangé : contacts qui coupent F₁ et F₂, face du congé, orientation, `check`.

**Points d'arrêt** (PR 267). Aucun n'est ajouté : la calotte est un calcul borné (6 ms pour la
nervure en stade entière). `fillet_full_round` s'arrête aux points d'arrêt du congé de la copie,
puisqu'il lui passe ses options. C'est maintenant dit (`FilletOptions::stop`, la documentation
de `fillet_full_round`, [brep_cooperative_stop.md](brep_cooperative_stop.md)) et testé
(`tests_brep_stop.blends` : 3 points sur une nervure en stade, arrêt avant, pendant, rappel qui
lève, modèle intact). La marche de la géométrie n'a toujours aucun point d'arrêt.

### 2.5 Ce qui a été décidé sans être soumis

- **Le côté concave est accepté** (rainure de clavette, matière ajoutée) : même code ;
  l'orientation vient des fuseaux.
- **Un bout à la fois** : un bout arrondi et un bout plat sur la même M, chacun traité pour
  lui (testé).
- **Pas de contrôle de repli propre à la calotte** : c'est la boule elle-même, déjà contrôlée à
  sa station (question 18) et contre E (point 3).
- **Le conseil de chaque refus géométrique** est « fillet the edges of the middle face instead,
  at a radius under half its width ». Il est suivi dans chaque test, au rayon 0,4 r : congé de la
  chaîne des arêtes du dessus. Un rayon de 0,8 r échoue sur les bouts B-spline très courbes
  (« the radius exceeds a radius of curvature »). Le message reste une indication, pas une
  garantie.

## 3. Écarts au document du palier

- La hauteur du cercle de contact sur un cône : au-dessus du centre, pas en dessous. Le volume du
  bout à dépouille en forme fermée (§ 2.1).
- La dernière boule à la station où le contact croise l'arête E ∩ F₁, et non au sommet du guide
  (§ 2.4).
- L'arc de section est le cercle caractéristique, pas toujours un grand cercle : la pointe
  arrondie d'une nervure qui se rétrécit est acceptée (§ 9, point 1).
- Les conditions 2 à 4 de la question 16 sont lues sur la géométrie, quel que soit le type de E
  (§ 9, point 2).
- Une face de bout rencontrée par M le long de plusieurs arêtes est acceptée (§ 2.4).
  C'est ce qui rend opérant le conseil `unify_faces` (§ 4) : après réunification des deux quarts
  de cylindre, les deux arcs du dessus restent deux arêtes, car `unify_faces` ne joint pas deux
  courbes différentes.
- **Dépouilles différentes.** Le document les donnait refusées (condition 2). À l'analyse, une E
  conique tangente aux deux flancs, dont l'axe est dans le plan bissecteur et dans le plan de la
  station, est coaxiale à la boule et serait acceptée. Une E à axe vertical n'est tangente qu'à un
  flanc, et elle est refusée comme telle. Le refus « non coaxial » est testé sur un bout B-spline
  de travers, non sur des dépouilles différentes, faute de solide simple.
- Numérotation : le bout arrondi est la PR 6 du palier, les ensembles de faces la PR 7 (§ 9,
  point 8). Le plan et le bilan du palier sont mis à jour.

## 4. Refus

Tous les refus sont `NonGeneric`, sans raison (`Unspecified`, comme le reste de
`fillet_full_round`), et laissent le modèle inchangé. Chacun est testé (`rounded_end_refusals` :
message, entités nommées, nombre d'entités inchangé, conseil suivi).

| Cas | Message (début) | Entités nommées | Conseil vérifié |
|---|---|---|---|
| E tangente à un seul côté (bout en D : arc de 0,4 depuis F₁, vif sur F₂) | « an end face tangent to one side only (rounded on one side, sharp on the other: not handled) » | M, E, le côté tangent | congé des arêtes de M à 0,1 : construit |
| E de travers (B-spline tangente à F₁ en x = L, à F₂ en x = L + 0,1) | « a rounded end not coaxial with the last ball (sides of different drafts?): the contact on the second side meets the end face 0.100000 away from its edge with it » | M, E, F₂ | construit |
| E en demi-ellipse (0,4 le long de la nervure) | « a rounded end the last ball does not touch along a circle (an end face not of revolution about its centre, or of another radius): the circle is 0.007472 off the end face » | M, E | construit |
| E coupée au-dessus du centre (un patin sous le bout jusqu'à z = 0,85) | « the circle where the last ball touches the end face leaves it (the end face ends higher or lower than the ball there) » | M, E | construit |
| bout en deux quarts de cylindre | « a rounded end of several faces (not handled): unify them first (unify_faces), the end then one face tangent to both sides » | M et les faces du bout | `unify_faces` puis le congé : construit, volume à 10⁻⁹ |

Deux autres messages ne sont pas atteints par un test, faute de solide qui y mène : la sphère
impossible à repérer hors de ses pôles, et l'arc sans pcourbe sur E dans la tolérance. Ce sont
des gardes internes.

## 5. Ce qui ne change pas

Restent inchangés :
- les fins libres, les boucles, la couture déplacée ;
- la même face des deux côtés, qui n'est pas combinée à un bout arrondi dans les tests (pas de
  solide simple ; le chemin est le même) ;
- les congés d'arête (`caps` toujours vide) ;
- les autres refus.

Le test `refusals_of_ends` construit maintenant la nervure à bout arrondi qu'il refusait.

## 6. Tests

| Cas (test) | Attendu | Mesuré |
|---|---|---|
| nervure en stade seule, L = 2, w = 0,5, h = 1, tol = 10⁻⁷ (`rounded_end_stadium_rib`) | valide, deux faces de plus, 2 sphères, 3 cylindres ; volume (2 L r + π r²) h − (2 r² (1 − π/4) L + π r³/3) à 10⁻⁹ ; sommets coupés à z = h − r ; `full_round_geometry` : 2 calottes, centres sur les axes, rayon r | 1,1263366198300 contre 1,1263366199613 (1,3·10⁻¹⁰) ; 6 ms |
| **scénario** : la même nervure sur une plaque 4 × 2 × 0,5 (`rounded_end_on_a_plate`), tolérance par défaut et 10⁻⁷ | 11 faces avant, 13 après, 2 sphères, 3 cylindres ; 5,126336619961277 | valide ; `signed_volume` 5,1263366244 (4,4·10⁻⁹) et 5,1263366268 (6,8·10⁻⁹), écart de l'intégration sur le dessus de la plaque troué par le booléen : il est de 1,4·10⁻⁹ sur le solide donné ; test à 5·10⁻⁸ ; relu par OCCT, voir plus bas |
| un bout arrondi, l'autre plat (`rounded_end_on_one_end`) | 1 sphère ; forme fermée à 10⁻⁹ | vérifié |
| **scénario C** : rainure de clavette (`rounded_end_keyway`) | 13 faces, 2 sphères ; 7,59147310454834 | `signed_volume` 7,5914731186 (1,4·10⁻⁸ ; le bloc donné en est déjà à 1,06·10⁻⁸) ; test à 10⁻⁷ ; relu par OCCT, voir plus bas |
| nervure en stade à dépouille 8°, bouts demi-cônes, cousue (`rounded_end_drafted`) | 2 sphères, 1 cylindre ; ôté L · 2 r² (tan b − b) + 2 π r³ (1 − sin α)² / (6 (1 + sin α)) | 1,5414422557401 contre 1,5414422558866 (1,5·10⁻¹⁰) |
| dessus en pente z = 1,2 − 0,1 x devant des bouts verticaux (`rounded_end_sloped_top`) | t* à plus de 10⁻³ des sommets du guide, centres sur les axes ; valide, 2 sphères | t* = −1,030 et 0,980 (guide sur [−1,005 ; 1,005]) ; valide ; pas de forme fermée |
| nervure qui se rétrécit de 0,6 à une pointe arrondie de rayon 0,15 (171° de cercle), nervure qui s'élargit de 0,1 vers un bulbe de rayon 0,3 (209°) (`rounded_end_tapered_tip`) | centre de la dernière boule sur l'axe de la pointe, rayon de la pointe ; valide, 1 sphère, 1 cône | vérifiés à 10⁻⁹ ; 171,4° et 209,1° |
| bouts B-spline non rationnels interpolés par 129 points (`rounded_end_of_a_fitted_bspline`, § 10, I1) | 2 sphères ; volume des bouts exacts | 2,2·10⁻⁹ (test à 10⁻⁸) |
| bout presque tangent, nervure et clavette (cousue), échelles 1, 100 et 1000, `angular_tol` 10⁻⁵ et 10⁻⁷ ; arcs à 3·10⁻⁶, 9·10⁻⁶, 3·10⁻⁴, 3·10⁻³ rad des flancs (`rounded_end_nearly_tangent`, § 10) | refus nommant le bout presque tangent au-delà d'`angular_tol`, modèle inchangé ; le premier refus commence par le bout presque tangent et donne à la fois l'`angular_tol` et le `tol` à dépasser ; le conseil suivi **à la lettre** (les deux relevés de 5 % au-dessus des valeurs lues dans le message) construit après **un seul** refus ; 1,01·10⁻² à l'échelle 1 et 3·10⁻² à l'échelle 100 : fin libre refusée, bout nommé, conseil suivi construit ; 3·10⁻² à l'échelle 1 : fin libre | vérifiés (32 cas) |
| sommet de la face de bout décalé dans tol (sinus 5·10⁻⁷ à 3·10⁻⁶ d'un côté, tangente de l'autre) (`rounded_end_vertex_off_the_end_face`, § 10) | bout arrondi, valide, 1 sphère, la sphère G1 avec la face de bout à 10⁻⁵ | vérifiés |
| bout gauche hors du cercle au-delà de tol, bout droit presque tangent (`rounded_end_refusal_of_the_other_end`, § 10) | le refus du bout gauche, son message et ses entités gardés, sans mention du bout presque tangent | vérifié |
| nervure courbe (quart de cercle de rayon 2, w = 0,4), bouts arrondis (`rounded_end_curved_rib`) | 1 tore, 2 sphères ; Pappus + π r³/3 à 10⁻⁹ | 6,5·10⁻¹¹ |
| bouts B-spline rationnels (demi-cylindre ; demi-cône de 8°) (`rounded_end_of_a_bspline`) | 2 sphères ; les volumes des bouts primitifs à 10⁻⁹ | 1,3·10⁻¹⁰ et 1,5·10⁻¹⁰ ; 1,2 s (projection de la pcourbe, § 2.4) |
| dessus d'une nervure droite qui touche sa face de bout plate par deux arêtes, cousue (`end_face_met_along_two_edges`) | refusée par la PR 3 (« prow ») ; une fin libre, le volume de la nervure sans ce sommet | vérifié à 10⁻⁹ |
| refus (`rounded_end_refusals`) | les cinq du § 4 | vérifiés |
| nervure à bout arrondi de `refusals_of_ends` (refusée par la PR 3) | construite, 1 sphère | vérifié |
| arrêt (`tests_brep_stop.blends`) | `fillet_full_round` : arrêt avant, à chaque point, rappel qui lève, puis succès ; modèle intact | 3 points d'arrêt |
| OCCT (`tests_brep2_occt.full_round_rounded_ends`) : la nervure abaissée aux centres fusionnée avec le cylindre et les deux boules ; le bloc coupé par la rainure jusqu'aux centres, le cylindre et les boules | référence OCCT à 10⁻⁹ de la forme fermée ; le résultat relu par OCCT à 10⁻⁹ à tol = 10⁻⁷, à 3·10⁻⁹ à la tolérance par défaut ; faces, validité | référence : 2,3·10⁻¹³ et 1,6·10⁻¹⁴ ; relu à tol = 10⁻⁷ : 1,2·10⁻¹⁰ et 7,9·10⁻¹¹ ; à 10⁻⁶ : 2,0·10⁻⁹ et 1,3·10⁻⁹ |
| Python (`test_fillet_full_round_rounded_ends`, `test_fillet_full_round_rounded_end_refused`) | le scénario et la clavette ; `EdgeBlend.caps` ; le refus du bout en D et son conseil | vérifiés |
| galerie (`full_round_stadium`, via `test_examples.test_fillets`) | valide, maillage fermé, volume à 10⁻⁶ en relatif | vérifié |

**Le scénario à 10⁻⁹.** La forme fermée est juste : la référence OCCT la donne à 2·10⁻¹³ près.
Le solide construit l'atteint à 1,2·10⁻¹⁰ à tol = 10⁻⁷, la tolérance des autres tests de volume
du congé tritangent. Il est à 2·10⁻⁹ à la tolérance par défaut, l'écart suivant les pcourbes à
tol / 10. En revanche, `signed_volume` de gbs ne permet pas de vérifier 10⁻⁹ sur ces solides
issus d'un booléen : il se trompe déjà de 1,4·10⁻⁹ et de 1,06·10⁻⁸ sur les solides donnés. C'est
le défaut connu de l'intégration (bilan du palier, § 9). Les tests gbs mesurent donc à 5·10⁻⁸ et
10⁻⁷ (au moins cinq fois l'écart mesuré, pour les autres plateformes, § 10, M2), et le 10⁻⁹ est
vérifié par OCCT.

**Comptes** (build Release, env `dev-3.13`, OCCT activé) :
- ctest `-j16` : **1095/1095**, dont les 22 tests `doc_` du guide fusionné dans la branche
  (1073 avant la fusion du guide) ;
- `tests_brep_full_round` : 69 cas (54 + 15) ;
- pytest (`python -s -m pytest` sur `python/tests`, le module copié hors du dépôt) :
  **236 passés**, dont les tests de documentation du guide (`test_doc_examples.py`,
  `test_doc_geometry_examples.py`) ; 199 avant la fusion du guide (196 + 3 de cette PR).

Aucun avertissement de compilation nouveau. Seul reste celui de `strip` sur la signature du
module Python, qui vient de l'outillage.

## 7. Illustration

La note d'illustration est montrée à la validation et reste hors du dépôt. Elle contient la
nervure en stade avant et après, une vue rapprochée de la calotte au bout, et la rainure de
clavette avant et après. Ce sont des rendus réels, faits avec le module de cette branche.

## 8. Estimation

| Partie | Prévu (h) | Passé (h, environ) |
|---|---|---|
| géométrie (détection, dernière boule, contrôles) | 2,5 | 2 |
| topologie (`Cap`, `cap_end`, bouts courts, coupe de E) | 3 | 1,5 |
| `BlendCap`, Python | 1 | 0,5 |
| tests C++, Python, OCCT (dont les solides à dépouille et en pente) | 4,5 | 3,5 |
| galerie, note, News, illustration | 1,5 | 1,5 |
| E en plusieurs faces ; arrêt déclaré | 1,5 | 1 |
| **Total** | **12 à 15** | **≈ 10** |

## 9. Points validés (30 nov. 2026)

Le scénario d'usage a été validé : la nervure en stade sur une plaque, et la rainure de clavette.
Réponse oui aux huit points :

1. **La calotte est bornée par le cercle caractéristique** : le bout arrondi est accepté quand le
   rayon varie au bout (pointe arrondie). Fait, testé (`rounded_end_tapered_tip`).
2. **Les conditions sont lues sur la géométrie** (la boule touche E le long d'un cercle), et un
   bout B-spline de révolution est accepté. Fait, testé (`rounded_end_of_a_bspline`).
3. **Le refus du bout tangent d'un seul côté est gardé**, avec son conseil vérifié par un test.
   Fait.
4. **`BlendCap` et `EdgeBlend::caps` sont publics**, en C++ et en Python, et l'ajout est non
   cassant. Fait.
5. **E en plusieurs faces** : message juste et conseil `unify_faces`, vérifié. Fait. Pour que le
   conseil aboutisse, une face de bout touchée par M le long de plusieurs arêtes est acceptée
   (§ 3).
6. **Une seule PR.**
7. **L'arrêt coopératif de `fillet_full_round` est déclaré et testé**, et
   `brep_cooperative_stop.md` est mis en accord. Fait.
8. **Renumérotation** : le bout arrondi devient la PR 6, les ensembles de faces la PR 7. Le plan
   du palier est mis à jour, y compris le signe de r sin α au § 3.6. Fait.

## 10. Relecture de afecb90

Verdict de la relecture : à corriger avant le push, un constat important et trois mineurs. Tous
sont traités ; deux constats antérieurs à la PR (A1 : une pcourbe évaluée hors de ses bornes à
l'échelle 1000 dans `coedge_uv` ; A2 : une exception qui s'échappe du booléen à l'échelle 1000)
iront dans une autre PR.

| Constat | Cause | Correctif | Test (échoue sans le correctif) |
|---|---|---|---|
| **I1 (important)** : un bout B-spline non rationnel interpolé sur le demi-cercle (129 points, sinus 2,65·10⁻⁶ avec le flanc au sommet) n'était pas reconnu comme bout arrondi ; il partait en fin libre, refusée par un message qui ne parlait pas de bout arrondi et sans conseil | `tangent_at` codait en dur un seuil de 10⁻⁶ sur le sinus, alors que `cap_of` accepte ensuite une face qui tourne de `angular_tol` (10⁻⁵ par défaut) | `tangency` rend le sinus ; un bout est tangent sous `angular_tol` (la tolérance des options). Un bout presque tangent aux deux côtés (au-delà de `angular_tol`, sous 10⁻²) reste une fin libre ; si celle-ci est refusée (contact rasant), le refus nomme le bout presque tangent et conseille de relever `angular_tol`, puis `tol` si le cercle de la boule s'écarte de la face (le congé des arêtes de M ne passe pas : leur chaîne y fait un coude du même angle). Le refus « does not touch along a circle » dit aussi de relever `tol` pour un bout voulu arrondi. La pcourbe de l'arc sur E se fait à deux fois son écart mesuré à E, s'il dépasse tol / 10 | `rounded_end_of_a_fitted_bspline` (sans le correctif : refus de fin libre) ; `rounded_end_nearly_tangent` (sans le correctif : 3·10⁻⁶ refusé ; 3·10⁻⁴ et 3·10⁻³ refusés par le message de fin libre, sans conseil ; 3·10⁻² : fin libre, inchangé) |
| **M1** : le test de la pointe arrondie disait « more than a half turn », son arc fait 171° | des flancs qui convergent touchent le cercle en avant de son centre | commentaire corrigé ; cas en bulbe ajouté (L = 1, w0 = 0,1, ρ = 0,3 : 209°, l'angle vérifié dans le test). Le code tenait déjà (sondes de la relecture) | `rounded_end_tapered_tip` (le cas à 209° ; pas d'échec sans correctif, le code n'a pas changé) |
| **M2** : marges étroites des tests de volume sur la plaque et la clavette (6,8·10⁻⁹ mesuré pour 10⁻⁸, 1,4·10⁻⁸ pour 2·10⁻⁸) | l'imprécision de `signed_volume` sur les solides issus d'un booléen, pas le congé | 5·10⁻⁸ et 10⁻⁷ (cinq à sept fois l'écart), avec la raison dans le commentaire ; la précision de 10⁻⁹ reste vérifiée par OCCT (`full_round_rounded_ends`). Mêmes marges en Python | `rounded_end_on_a_plate`, `rounded_end_keyway`, `test_fillet_full_round_rounded_ends` (marge seule, pas d'échec à montrer) |
| **M3** : `BlendCap.t` sans docstring en Python ; rien n'affirmait que `caps` est vide hors du congé tritangent | oubli | docstring ajoutée ; test | `test_fillet_and_chamfer_geometry` : `caps` vide pour un congé à rayon, un congé à loi de rayon et un chanfrein, docstrings de `BlendCap.t` et `EdgeBlend.caps` (sans le correctif : `BlendCap.t.__doc__` vide, échec) |

### Relecture de 800f4cf

Verdict : à corriger avant le push. Les quatre constats précédents sont levés, la détection est
juste, mais le conseil des nouveaux refus ne menait pas au résultat quand on le suivait.

| Constat | Cause | Correctif | Test (échoue sans le correctif) |
|---|---|---|---|
| **I1 (important)** : le conseil « raise tol over that gap » ne convergeait pas. Suivi à la lettre, il demandait jusqu'à six essais, ou bouclait sans fin (écart réel de 2,25·10⁻⁶ affiché « 0.000001 ») ; l'angle s'affichait « 0.000000 rad » à `angular_tol` = 10⁻⁷ | `cap_of` refusait au premier échantillon au-delà de tol, pas au plus grand écart, et `std::to_string` n'affiche que 6 décimales | l'écart et l'angle sont mesurés en 11 points de l'arc, extrémités comprises, puis le refus donne leur maximum, avec 3 chiffres significatifs (`std::format("{:.3g}")`, comme les refus de `blend.h`) ; même format pour l'angle du bout presque tangent et l'écart « not coaxial ». La valeur reste dans le message et non dans `BuildError::limit` : `fillet_full_round` remet `limit` à NaN (ses refus sont sans raison, PR 266), et `limit` désigne la taille demandée d'un congé, pas une tolérance | `rounded_end_nearly_tangent` lit le nombre dans le message et relève `angular_tol` ou `tol` de 5 % au-dessus (`follow_advice`) : nervure et clavette, échelles 1, 100 et 1000, `angular_tol` 10⁻⁵ et 10⁻⁷, une étape par refus. Sans le correctif, la suite du conseil n'aboutit pas |
| **I2** : un sommet de la face de bout décalé dans tol (au-delà de sa surface) menait au refus « has no pcurve on it within the tolerance », sans conseil ; 800f4cf avait élargi la bande où cela arrive | l'écart de l'arc à E n'était mesuré qu'aux 9 points intérieurs, pas à ses extrémités, et la pcourbe était ajustée sous cet écart | l'écart mesuré aux extrémités aussi (même correctif que I1) | `rounded_end_vertex_off_the_end_face` (sinus 5·10⁻⁷ à 3·10⁻⁶ : valide, 1 sphère, G1 à 10⁻⁵ ; sans le correctif : refus « no pcurve ») |
| **M1** : l'ajout « nearly tangent » remplaçait n'importe quel refus NonGeneric, même celui de l'autre bout, et écrasait ses entités | condition limitée au code d'erreur | n'est complété que le refus qui nomme la face de ce bout ; le message d'origine et ses entités sont gardés, l'indication est ajoutée à la suite (M est ajoutée aux entités si elle manque) | `rounded_end_refusal_of_the_other_end` (sans le correctif : le message parle du bout droit) |
| **M2** : au-delà de 10⁻², les refus de fin libre ne disaient rien (1,01·10⁻² : « end curve cannot be approximated » ; 3·10⁻² à l'échelle 100) ; seuil arbitraire | seuil choisi sans critère | `nearly_tangent` = 0,17 (10°), avec la justification dans le code : l'indication ne fait que compléter un refus de ce bout, une fin libre qui se construit n'est pas touchée, donc la borne peut être large. Sous environ 10⁻² la fin libre est mal posée, et au-delà elle l'est aussi quand le congé est grand devant `approx_tol` | `rounded_end_nearly_tangent` : 1,01·10⁻² à l'échelle 1 et 3·10⁻² à l'échelle 100 sont refusés en nommant le bout, et le conseil suivi construit (sans le correctif : refus muet) |
| **M3** : la documentation d'`angular_tol` ne disait pas son rôle dans la détection | oubli | `FilletOptions::angular_tol` et sa liaison Python le disent | — (texte) |
| **M4** : § 10 « à la tolérance de son écart » au lieu de « deux fois » ; § 6 « conseil suivi construit », faux avant I1 | — | texte corrigé ; le § 6 décrit le test qui suit le conseil à la lettre | — (texte) |

Les constats antérieurs A1 et A2 (échelle 1000 : `coedge_uv`, le booléen) ne sont pas traités ici.
C'est pourquoi la clavette des tests à l'échelle 1000 est cousue plutôt que construite par un
booléen.

### Retours d'usage de la documentation

Le rédacteur du guide, premier utilisateur de l'API, a buté sur les messages de refus (rapport
d'usage, scripts à l'appui). Chaque point est corrigé, avec un test qui suit le conseil à la
lettre.

| Retour | Correctif | Test |
|---|---|---|
| **Bout presque tangent : deux refus à suivre**, et un message qui s'ouvrait sur le refus de la fin libre, sur lequel l'utilisateur ne peut pas agir | Le refus commence par le bout presque tangent : le sinus de son angle et l'`angular_tol` courant. Il donne dès ce premier refus l'`angular_tol` à dépasser (le plus grand de ce sinus et du tournant de E le long de l'arc) et, si l'écart dépasse `tol`, le `tol` à dépasser : l'écart au cercle qu'aurait la calotte. Ces valeurs viennent de la boule mesurée comme si le bout était arrondi : `cap_of` en mode mesure (`CapMeasure`), sans refuser. Le refus de la fin libre suit, entre parenthèses | `rounded_end_nearly_tangent` : dans ses 32 cas (nervure et clavette, échelles 1, 100 et 1000, `angular_tol` 10⁻⁵ et 10⁻⁷, sinus 3·10⁻⁶ à 3·10⁻², bout seul refusé pour son écart compris), le conseil lu dans le message construit après **un seul** refus ; le début du message et l'`angular_tol` courant sont vérifiés |
| **Unité de l'angle** : « rad », alors qu'`angular_tol` est un sinus ; la valeur courante n'était pas donnée | Les messages disent « sine », la grandeur que compare l'option, et affichent « over angular_tol = … » ou « over tol = … » à côté de la valeur mesurée. La documentation d'`angular_tol` (C++ et Python) le dit déjà sinus | les messages vérifiés dans `rounded_end_nearly_tangent` et dans l'exemple du guide |
| **Conseil déraisonnable** : relever `tol` à 0,05, un cinquième du rayon, pour une demi-ellipse | Relever `tol` (ou `angular_tol`) n'est conseillé que si l'écart vaut au plus 5 % du rayon de la boule (un sinus de 0,05 pour le tournant). C'est le même seuil que la fenêtre du bout presque tangent : un cercle décalé d'eps de l'axe est à eps de la boule, avec un sinus d'environ eps / r. Au-delà, le message dit que la face n'est pas de révolution autour de l'axe de la boule, que le bout arrondi ne s'applique pas, et conseille de congéer les arêtes. La fenêtre passe de 10° à 3° pour s'accorder avec ce seuil | `rounded_end_refusals` : demi-ellipses de 0,4 et 0,3 ; « a rounded end does not apply », sans « raise tol » |
| **Message faux** pour un bout en plusieurs faces dont l'une est coplanaire au flanc : il annonçait « then one face tangent to both sides » | Le message dit désormais : « the faces that lie on one surface then make one face, a rounded end if it is tangent to both sides » | `rounded_end_refusals` : le bout en D au flanc tracé en deux arêtes ; message vérifié ; après `unify_faces`, refus « tangent to one side only » |
| API Python : centre de `SphericalSurface`, `FaceId` contre `FaceUse` | non traité ici : ajouts d'API reportés | — |

Les pages du guide qui citent ces messages sont mises à jour, à titre d'exception pour ce tour :
`08_fillets_and_chamfers.md`, `examples/full_round.py`, `architecture/fillets.md`, `limits.md`.
Elles décrivent maintenant un seul refus à suivre.

