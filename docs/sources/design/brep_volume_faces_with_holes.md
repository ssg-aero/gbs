# Volume signé exact sur les faces à trous

| | |
|---|---|
| PR | branche `fix/brep-volume-faces-with-holes` |
| Document de référence | [brep_pr08_solid.md](brep_pr08_solid.md), § 3.1 (`face_volume_integral`, `signed_volume`) |
| Fichiers | `gbs-brep/closure.h`, `gbs/offsets.h` (`surface_flat_knots`), `tests/tests_brep_solid.cpp`, commentaires de `tests/tests_brep_boolean.cpp`, `tests_brep_split.cpp`, `tests_brep_sweep.cpp`, `tests_brep_mesh.cpp`, `brep_pr08_solid.md` (renvoi), `News.md`, cette note |
| Statut | À valider (revue de code : § 8) |

## 1. Objectif

`signed_volume(m, shell, n)` sert à `make_solid` et à `check` pour orienter les
solides, et à `boolean.h` pour distinguer solides et cavités. Le lecteur STEP
l'appelle donc deux fois par solide. Les tests de booléens, de balayage et de
découpe s'en servent aussi pour mesurer les volumes. Il était faux sur les faces
à trous et sur les faces découpées.

Cas de référence : une boîte 2 × 1,5 × 1, évidée à 0,1 et ouverte sur le dessus
(`cut` par la boîte 0,1..1,9 × 0,1..1,4 × 0,1..1). Le résultat a 11 faces planes,
dont l'anneau du dessus, percé d'un trou. Volume exact : 0,894 (maillage : 0,894).

| n | 64 | 160 | 256 |
|---|---|---|---|
| avant | 0,88103 | 0,89775 | 0,89489 |
| après | 0,894 | 0,894 | 0,894 |

## 2. Diagnostic

`face_volume_integral` calculait ⅓ ∬ S · (Su × Sv) du dv par la règle du point
milieu sur une grille n × n de la boîte (u,v) du contour extérieur. Une cellule
comptait quand son centre était dans la région (contour moins trous).

Le trou était bien soustrait. L'erreur venait de l'appartenance par centre : tout
bord qui ne tombe pas sur une ligne de la grille coûte de l'ordre d'une cellule
d'aire sur sa longueur. Sur l'anneau, paramétré sur [0, 1]², le trou va de 0,05 à
0,95 en u et de 0,0667 à 0,9333 en v. Il ne tombe sur la grille pour aucun n
usuel. La face donnait 0,22375 au lieu de 0,22 à n = 160. L'erreur est en O(1/n),
sans signe constant : elle varie de façon erratique avec n (tableau ci-dessus).

## 3. Contenu

### 3.1 Intégrale sur les contours (théorème de Green)

Soit f(u, v) = S · (Su × Sv) et F(u, v) = ∫ de u₀ à u de f(s, v) ds. Alors
∂F/∂u = f et, par Green, sur une région dont le bord est parcouru dans le sens
direct (contour extérieur trigonométrique, trous horaires) :

```
∬_région f du dv = ∮_bord F(u, v) dv
```

Il n'y a plus de test d'appartenance. Chaque fil compte avec le sens attendu de
lui : direct pour le contour extérieur, indirect pour un trou, quel que soit son
propre sens. L'aire signée de son polygone (16 points par co-arête) donne ce
sens ; un fil parcouru à l'envers voit sa contribution changer de signe. La
région est ainsi la même que pour l'ancienne grille, qui ignorait les sens, même
sur une face que `check` signale (`OuterWireNotDirect`, `InnerWireNotIndirect`).
Dans un fil, chaque co-arête est prise dans son sens (une co-arête `Reversed`
comptée négativement).

`u₀` est le plus petit u des nœuds des règles le long des fils. N'importe quelle
constante conviendrait ; celle-ci garde F dans la boîte des points où il est
calculé.

### 3.2 Quadratures

Les intégrales utilisent la règle de Gauss-Legendre à 10 points de Boost
(`boost::math::quadrature::gauss<T, 10>`, tabulée, exacte jusqu'au degré 19).
Soit k = max(2, n / 16) et les nœuds de la surface donnés par
`surface_flat_knots` (`gbs/offsets.h`) : ceux d'une B-spline, rationnelle ou non,
ou de la base d'une surface décalée.

- **le long de chaque pcurve** : sur ses intervalles lisses (`smooth_spans` de
  `gbs/curvebreaks.h` : nœuds d'une B-spline, jonctions d'une composite), coupés
  là où la pcurve traverse un nœud de la surface, en u ou en v. Les traversées
  sont repérées sur un polygone de 8 cordes par intervalle, puis placées par
  dichotomie. Chaque morceau est coupé en parts égales, de 1 à k, au prorata de
  sa longueur en (u,v) rapportée à la taille de la boîte. Un point où dv/dt est
  nul (iso-v, arête dégénérée à un pôle) ne donne pas de nœud.
- **le long de u (calcul de F)** : sur k panneaux égaux de la largeur des nœuds
  en u, coupés aux nœuds en u de la surface. Les intégrales de u₀ jusqu'à chaque
  coupure sont **tabulées** en v : aux 16 points de Tchebychev de chaque
  intervalle de v (k intervalles égaux, coupés aux nœuds en v), calculées quand
  un nœud tombe dans l'intervalle pour la première fois. Elles sont interpolées
  en v (formule barycentrique, degré 15). F en un nœud vaut l'interpolée jusqu'à
  la dernière coupure avant u, plus une règle sur le reste du panneau.

Exactitude, à l'arrondi près, quel que soit n et quels que soient les trous :

- **face plane à pcurves droites** : f est polynomiale de bas degré ;
- **B-spline polynomiale de degré 3 au plus, pcurves droites** : dans une cellule
  de nœuds, f est de degré (8, 8), F de degré (9, 8), donc de degré 17 le long
  d'un segment (règle exacte jusqu'à 19). Les intégrales tabulées sont de degré 8
  en v (interpolation exacte jusqu'à 15). Les morceaux étant coupés aux
  traversées de nœuds, chaque règle reste dans une cellule.

Ailleurs, l'erreur décroît comme une puissance élevée de 1/n.

Un paramètre hors des bornes de la surface de 1e-5 de leur étendue au plus est
ramené sur elles : une pcurve à sa tolérance d'un bord en sort de quelques 1e-9,
et une B-spline lève une exception dès 2,2e-14 hors de ses bornes. L'erreur ainsi
introduite est du second ordre en l'écart. Au-delà, la surface est évaluée telle
quelle (une surface fermée prise dans un autre tour).

### 3.3 Coût

Un nœud coûte une règle le long de u (10 évaluations de f, soit 30 de la
surface) et une interpolation à 16 points, quel que soit le nombre de panneaux.
Une table coûte 16 × 10 évaluations de f par panneau, pour chaque intervalle de
v où tombe un nœud. Le coût suit donc le nombre de nœuds le long des fils plus
celui des cellules de nœuds rencontrées, et non leur produit.

Mesures (n = 64, une face ou les fichiers STEP des tests) :

| Cas | grille (avant) | Green sans tables (1re version) | Green avec tables |
|---|---|---|---|
| 24 fichiers STEP des tests | 10,8 ms | 18,0 ms | 13,2 ms |
| B-spline de 100 travées en u, pcurves de 100 travées | 0,28 ms | 284 ms (7,2 millions d'évaluations) | 15 ms (350 000) |
| 100 travées, pcurves de 400 travées | 0,26 ms | 1 153 ms | 29 ms |
| 400 travées, pcurves de 400 travées | 0,29 ms | 4 640 ms | 58 ms |

La grille faisait n² évaluations quelle que soit la face, mais sa précision était
d'ordre 1. La première version recalculait F depuis u₀ en chaque nœud, en
sommant tous les panneaux : son coût suivait le produit des travées des pcurves
par les nœuds en u de la surface. Sur une surface à nombreux nœuds dans les deux
sens, le coût des tables suit le nombre de cellules rencontrées, ce qui est le
minimum pour une intégrale exacte par cellule.

### 3.4 API

Inchangée : `face_volume_integral(m, face, n = 64)` et
`signed_volume(m, shell, n = 64)`. Le paramètre n garde son sens de finesse, mais
sa valeur ne correspond plus à une grille ; en dessous de 48, k vaut 2.

`surface_flat_knots(s)` (`gbs/offsets.h`) devient public. C'était
`offset_detail::knots`, déjà utilisé par `offset_margin`. `closure.h` inclut
désormais `gbs/offsets.h`.

## 4. Résultats

Écart relatif au volume exact, n = 64 :

| Solide | avant | 1re version | après |
|---|---|---|---|
| boîte ouverte (anneau plan) | 1,5e-2 | < 1e-15 | < 1e-15 |
| sphère (une face naturelle) | ~1e-4 | 8e-11 | 7,4e-11 |
| tore (une face naturelle) | ~1e-10 | 1,4e-10 | 1,4e-10 |
| cylindre fermé par deux disques découpés | ~1e-3 | 5,7e-8 | 5,7e-8 |
| face sur un patch bicubique de 3 × 3 travées, pcurves droites | 4,9e-3 | 9,1e-6 | < 1e-14 |

Sur la sphère, le tore et le cylindre, l'écart ne dépend plus de n (le même à 64
et à 160). Il vient de leur représentation et, pour le cylindre, des pcurves
circulaires, approchées à la tolérance de `make_face` ; il ne vient pas de la
quadrature. Sur les solides des fichiers STEP, l'écart au volume exact est
inférieur à 1e-13 (sphère, tore partiel, coude torique, boîte), et de 4,5e-9 pour
le cylindre (pcurves de ses disques).

## 5. Tests (`tests_brep_solid`)

| Test | Couvre |
|---|---|
| `planar_face_with_holes` | face plane avec un trou rectangulaire et un trou triangulaire hors de toute grille : ⅓ z × aire à 1e-12 pour n = 2, 7, 64, 160 ; trou circulaire à 1e-7 ; la même face aux fils parcourus à l'envers (signalée `OuterWireNotDirect`) : même valeur |
| `volumes_of_boxes_with_holes` | boîte évidée ouverte (11 faces) et boîte percée de part en part (10 faces, valide par `check`) : volume à 1e-12 pour n = 7, 64, 160 ; volume du maillage de la boîte ouverte |
| `face_volume_converges` | remplace `face_volume_by_rows` (qui comparait la recherche des cellules ligne par ligne au test cellule par cellule, désormais sans objet) : faces de `plate_inch`, `band_with_hole`, `cylinder` et `sphere.stp`, n = 64 contre n = 512 à 1e-9 relatif |
| `volumes_of_step_solids` | solides de `box`, `sphere`, `cylinder`, `torus_elbow` et `occt_partial_torus.stp` contre leur volume exact : 1e-13 relatif, 1e-8 pour le cylindre (pcurves) |
| `face_volume_on_bspline_surfaces` | losange à pcurves droites sur un patch bicubique ondulé de 3 × 3 et 5 × 5 travées, pcurves d'une ou de 7 travées : même valeur à 1e-13 pour n = 2, 16, 64, 160 et 512 ; pcurves hors des bornes d'un patch bilinéaire de 1e-9 (un côté, un sommet, les quatre côtés) : pas d'exception, valeur exacte à 1e-9 ; surface de 100 travées et pcurves de 100 travées : moins de 600 000 évaluations de la surface (350 000 ; 7,2 millions sans les tables) |
| `curved_solids_volumes` | tolérances resserrées : sphère et tore 1e-8, cylindre à disques découpés 1e-6 (au lieu de 1e-3 et 3e-3) |

Toute la suite passe, y compris les volumes des booléens, des balayages, des
découpes et de la lecture et de l'écriture STEP.

## 6. Limites

- La précision sur une face découpée reste celle de ses pcurves : une pcurve
  approchée à 1e-7 donne un volume à 1e-7 près, pas mieux.
- Les coupures aux nœuds ne connaissent que les B-splines et la base d'une
  surface décalée. Sur une surface de révolution ou une extrusion d'une courbe
  B-spline, les nœuds de la courbe ne coupent ni les panneaux ni les morceaux :
  l'ordre baisse là, sans perte d'exactitude sur les faces planes.
- F est intégré de u₀ à u à travers la boîte des nœuds, y compris hors de la
  face. La surface doit pouvoir y être évaluée : c'est déjà ce que supposait la
  grille.
- Une pcurve qui sort des bornes d'une B-spline de plus de 1e-5 de leur étendue
  fait encore lever une exception (une face hors de sa surface).
- Les tables tiennent 16 valeurs par panneau et par intervalle de v rencontré :
  2,6 millions de réels au pire pour une surface de 400 × 400 travées, libérés en
  sortie.

## 7. Points à valider

1. Remplacement complet de la grille par l'intégrale de contour, sans option de
   repli.
2. Correspondance n → k = max(2, n / 16), la règle à 10 points de Boost et
   l'interpolation de degré 15 en v.
3. Chaque fil pris avec le sens attendu de lui, quel que soit le sien.
4. Paramètres ramenés sur les bornes jusqu'à 1e-5 de leur étendue.
5. `surface_flat_knots` public dans `gbs/offsets.h`, inclus par `closure.h`.
6. Suppression de `face_volume_by_rows`, remplacé par des tests de convergence
   et de volumes exacts.
7. Tolérances resserrées dans `curved_solids_volumes`.
8. Note séparée, avec un renvoi depuis le § 3.1 de `brep_pr08_solid.md`.

## 8. Revue de code

| Point relevé | Suite |
|---|---|
| La surface était évaluée au v exact des pcurves et jusqu'à leur u. Une B-spline lève une exception dès 2,2e-14 hors de ses bornes : une pcurve qui en sortait de 1e-9 faisait échouer le calcul (l'ancienne grille rendait 0,1583333335). Dans le lecteur STEP, la pièce était perdue (`make_solid`) ou toute la lecture échouait (`check`) | corrigé : un paramètre hors des bornes de 1e-5 de leur étendue au plus est ramené sur elles (erreur du second ordre en l'écart) ; au-delà, la surface est évaluée telle quelle (surface fermée dans un autre tour). Testé : un côté, un sommet, les quatre côtés à 1e-9 hors du patch, valeur exacte à 1e-9 |
| Coût : chaque nœud recalculait F depuis u₀ en sommant tous les panneaux. Le coût suivait le produit des travées des pcurves par les nœuds en u : 284 ms au lieu de 0,28 ms pour 100 × 100, 4,6 s pour 400 × 400 | corrigé : intégrales tabulées en v aux points de Tchebychev, interpolées (§ 3.3) : 15 ms et 58 ms ; 13,2 ms sur les fichiers STEP au lieu de 18,0. Testé par le nombre d'évaluations (350 000 au lieu de 7,2 millions) |
| Le volume dépendait du sens des fils en (u,v) : un trou parcouru dans le sens direct était ajouté, un contour horaire changeait de signe. `check` et `make_solid` ne vérifient pas ces sens avant le calcul | corrigé : chaque fil compte avec le sens attendu de lui, d'après l'aire signée de son polygone (§ 3.1). Testé : la face à trous aux fils inversés donne la même valeur |
| Les morceaux le long d'une pcurve n'étaient pas coupés aux traversées des nœuds de la surface : 9e-6 d'erreur à n = 64 sur un patch bicubique de 3 × 3 travées, et pire à n = 160 qu'à n = 64 sur 5 × 5 | corrigé : coupures aux traversées en u et en v, et intervalles des tables coupés aux nœuds en v ; règle à 10 points : exact à l'arrondi sur une B-spline polynomiale de degré 3 au plus à pcurves droites (§ 3.2). Testé à 1e-13 pour n = 2 à 512 |
| `detail::surface_knots_u` réécrivait deux fonctions existantes et ignorait la base d'une surface décalée | corrigé : `offset_detail::knots` devient `surface_flat_knots`, public, et sert aux deux directions |
| `face_volume_converges` ne comparait la méthode qu'à elle-même ; rien sur une B-spline à nœuds traversés, une pcurve hors bornes ni le coût | corrigé : `volumes_of_step_solids` (volumes exacts) et `face_volume_on_bspline_surfaces` |
| La note de la PR 8 décrivait toujours la grille ; cette note se trompait sur le coût et sur les points évalués | corrigé : renvoi dans `brep_pr08_solid.md` § 3.1, §§ 3.1 à 3.3 et 6 réécrits |
| La table de Gauss-Legendre écrite à la main doublait celle de Boost | corrigé : `boost::math::quadrature::gauss<T, 10>` (tabulée par Boost) |
| Boucles par indices sur les coupures et les intervalles | corrigé : `std::views::zip(x, x \| std::views::drop(1))`, l'idiome déjà employé dans gbs (`curve_pieces.h`, `bscanalysis.h`) ; `std::views::pairwise` manque à la libc++ d'Apple, avec laquelle la CI compile sur macOS. `std::ranges::upper_bound` pour la dernière coupure avant u |

## 9. Coût sur les faces à nombreux nœuds : mode borné, signe de l'orientation

### 9.1 Constat

Les coupures aux nœuds (§ 8) rendent l'intégrale exacte, mais son coût suit les
travées de la surface et non `n`. Les intégrales en u sont tabulées aux 16 points
de Tchebychev de chaque intervalle de v (un par travée), sur `k` + les nœuds en u
panneaux, avec 10 points chacun. Les nœuds des pcurves et leurs traversées des nœuds
de la surface ajoutent des morceaux. Sur une surface ajustée de 60 à 100 travées
par direction, c'est 4 à 16 millions d'évaluations par face, à n'importe quel `n`.
`make_solid` (orientation des shells) puis `check` (orientation des solides)
intègrent chacun le solide lu : un fichier STEP de telles faces se lisait 20 à 25
fois plus lentement que ses faces analytiques.

Cas neutre mesuré (pied d'aube de stator de `tests/in`, ses B-splines portées à 60
travées par direction par insertion de nœuds, même géométrie, écrit en STEP) :

| | master | branche |
|---|---|---|
| `read_step_file`, bord de fuite (9 faces) | 582 ms | 24 ms |
| `read_step_file`, bord d'attaque (9 faces) | 490 ms | 30 ms |
| `read_step_file`, bord de fuite, nœuds d'origine | 24 ms | 12 ms |
| `signed_volume` exact, n = 16 / 64 / 256 (bord de fuite, 60 travées) | 268 / 287 / 416 ms | 262 / 281 / 409 ms |
| `signed_volume` borné, n = 16 / 64 / 256 | — | 1,1 / 3,0 / 47 ms |

### 9.2 `VolumeAccuracy::Bounded`

`face_volume_integral` et `signed_volume` prennent un dernier paramètre
`VolumeAccuracy` (`Exact` par défaut : résultats inchangés).

- `Bounded` : `n` borne de nouveau le travail. Les nœuds ne sont des coupures que là
  où ils ne sont pas plus de `k = max(2, n / 16)` dans un intervalle : le long de u,
  le long de v, et le long d'une co-arête (nœuds de sa pcurve, traversées des nœuds
  de la surface). Sinon, seules les `k` coupures régulières servent, plus les **plis**
  (nœuds où la dérivée première saute : multiplicité égale au degré, ou tout nœud
  d'un degré 1, quand les points de contrôle de la dérivée diffèrent de part et
  d'autre).
- **Garde de relief** (§ 9.8) : les nœuds d'une surface ne sont écartés que si un
  panneau n'en manque pas une pente de plus de 2e-2, et ceux d'une pcurve de même à
  l'échelle d'un morceau. Sinon, la face (la co-arête) garde tous ses nœuds :
  l'intégrale exacte, à son coût. La base d'une surface décalée garde aussi ses nœuds.
- **Gain de travail** (§ 9.8) : les nœuds ne sont écartés que si le travail estimé est
  au moins divisé par 3. Sinon, l'intégrale est l'exacte.
- Là où aucun nœud n'est écarté, le résultat est l'intégrale exacte, au bit près
  (testé).
- `signed_volume` intègre, dans les deux modes, autour d'un point `x0` lié au
  shell, `(S - x0) · (Su × Sv)` (§ 9.7). Le volume d'un shell fermé n'en dépend
  pas, mais les faces se compensent beaucoup moins : sur le pied d'aube, à quelques
  centaines de millimètres de l'origine, la somme des |intégrales de face| autour
  de l'origine vaut 125 fois le volume. `face_volume_integral` garde l'origine :
  c'est la contribution d'une face.

Précision du mode borné (erreur relative, mesurée) :

| Cas | n = 16 | n = 64 | n = 256 | n = 512 |
|---|---|---|---|---|
| patch bicubique lisse de 100 × 100 travées, pcurves de 100 travées | 1,2e-6 | 1,9e-6 | 2,6e-8 | 2,1e-8 |
| le même à 200 × 200 travées | 3,1e-7 | 1,4e-7 | 3,2e-9 | 9,4e-10 |
| patch à pôles alternés (relief à l'échelle de la travée), 100 × 100 | 1,7e-1 | 7,4e-2 | 4,2e-5 | 4,3e-6 |
| pied d'aube, bord de fuite (shell, réf. : exact autour du même `x0`) | 8,1e-6 | 7,7e-6 | 5,3e-8 | — |
| pied d'aube, bord d'attaque (shell, idem) | 1,2e-5 | 2,0e-5 | 9,4e-7 | — |

Sur le pied d'aube, l'erreur du mode borné dépend du point `x0` : à n = 64, de 1e-7
autour d'un sommet à 2e-5 autour du point retenu (§ 9.7) ou du centre des sommets.
Il faut compter environ 1e-5 à n = 64 et 1e-6 à n = 256.

Le mode borné convient à une surface lisse d'une travée à l'autre, comme une surface
ajustée. Il ne convient pas à un relief plus fin que `1 / k` de la face : il faut
alors des panneaux aussi petits que ce relief. Depuis la passe de correction, un tel
relief est reconnu (§ 9.8) et la face est intégrée exactement : la ligne « pôles
alternés » du tableau vaut à n = 16 et 64 l'intégrale exacte (relief plus fin qu'un
panneau de 25 travées) ; à n = 256 et 512 (panneaux de 6 et 3 travées), la règle suit
le relief, et les erreurs du tableau restent.

Le travail de `Bounded` à `n` = 64 ne dépend presque pas des travées : 11 190
évaluations à 100 comme à 200 travées, contre 4,4 et 16,4 millions en `Exact`
(testé : moins de deux fois plus de travail pour deux fois plus de travées).

### 9.3 Signe de l'orientation : `detail::volume_sign`

`make_solid` et `check` n'ont besoin que du signe. `detail::volume_sign(m, shell, n)`
procède ainsi :

1. intégrer en `Bounded` à `n`, autour du point `x0` de `signed_volume` (§ 9.7). Si
   aucun nœud n'a été écarté, c'est l'intégrale exacte, et son signe est pris ;
2. sinon, si ce que les panneaux ont pu manquer (§ 9.8) reste sous le huitième du
   volume, intégrer encore en `Bounded` sur `k − 1` panneaux au lieu de `k` (3 pour
   k = 2), seulement les faces dont des nœuds ont été écartés. Le
   signe est pris si les deux estimations ont le même signe et si la somme des
   écarts **face par face**, en valeur absolue, est inférieure au huitième de la plus
   petite des deux ;
3. sinon, prendre le signe de l'intégrale exacte à `n`, comme `signed_volume`.

**Critère** : « même signe et Σ |a_f − b_f| < min(|a|, |b|) / 8 ». Ce n'est pas
une tolérance géométrique : c'est un test de convergence, sans unité. Le facteur 8
laisse à l'erreur de l'estimation une marge d'au moins 8 sur sa propre taille.

**Mode d'échec (vérification de 8fce4b4b)** : deux estimations fausses de la même
façon passaient. Cas de la revue : plaque de 1 × 1 × 1e-2, dessus bicubique de
160 × 160 travées à pôles alternés de ± 1,5e-2 (relief à l'échelle de la travée,
plus épais que la plaque). À n = 32 et 64 (k = 2 et 4, coupures emboîtées), les deux
estimations valaient −1,41e-2 et −1,27e-2, d'accord entre elles et de signe faux
(volume +1e-2) : `make_solid` retournait la plaque sans rien dire, `check` la voyait
bonne, et `fuse` avec une boîte disjointe échouait. Pour n < 48, k(n) = k(n/2) = 2 :
les deux estimations étaient identiques, et l'étape 2 acceptait toujours.

**Correction** (§ 9.8) : le relief plus fin qu'un panneau n'est plus écarté (garde de
`Bounded`, cause de l'erreur), la seconde estimation n'a aucune coupure commune avec
la première à l'intérieur d'un intervalle (k et k − 1, 2 et 3 pour n < 48), et
l'accord est jugé face par face (une erreur de face ne se cache plus derrière une
autre de signe contraire). Le signe n'est pris que si l'erreur possible, estimée
d'après les pentes manquées, est petite devant le volume : une plaque très mince à
relief faible, que la garde laisse passer, est ainsi renvoyée à l'exact. Cette
estimation n'est pas une borne prouvée ; elle dépasse l'erreur réelle dans tous les
cas mesurés (§ 9.8).

Le calcul autour de `x0` plutôt que de l'origine ne change le signe que pour un
shell dont l'écart de fermeture (ses arêtes dans leur tolérance), multiplié par sa
taille, dépasse le volume. Un tel shell est dégénéré dans les deux calculs.

Mesures :

- coût du signe sur les deux pieds d'aube : 6 et 11 ms
  avec les nœuds d'origine, au lieu de 11 et 19 ms pour l'intégrale exacte ; 9 et 15 ms
  à 60 travées, au lieu de 413 et 330 ms. Le temps de lecture est au § 9.8.

`n_volume` de `make_solid` garde son sens : la finesse du calcul.

### 9.4 Constat : l'intégrale exacte dépend de l'origine sur un shell lu

Un shell lu d'un fichier n'est fermé qu'à la tolérance de ses arêtes près. Sur un tel
shell, `∮ x0 · n dA` n'est pas nul, et l'intégrale exacte dépend de l'origine :

| | origine 0 | point de la boîte le plus proche de 0 (retenu) | un sommet | centre des sommets |
|---|---|---|---|---|
| bord de fuite (tolérance d'arête 1e-3 mm, à ~770 mm de l'origine) | 429,09277 | 429,07890 | 429,07886 | 429,07875 |
| bord d'attaque (idem, à ~180 mm) | 98,94877 | 99,02481 | 99,02591 | 99,02664 |

L'écart à l'origine 0 atteint 7,8e-4 en relatif. C'est l'écart de fermeture
multiplié par la distance à l'origine, et non une erreur de quadrature : à l'origine
0, l'intégrale à n = 64 et celle à n = 256 donnent la même valeur. Autour d'un
point lié au shell, les valeurs restent entre elles à 2e-5 près (l'écart de
fermeture multiplié par la taille du shell), contre 7,8e-4 autour de l'origine. Le
mode `Exact` intègre désormais autour d'un tel point (§ 9.7).

### 9.5 Tests (`tests_brep_solid`)

| Test | Couvre |
|---|---|
| `face_volume_bounded` | `Bounded` égal à `Exact` au bit quand aucun nœud n'est écarté ; patch lisse de 100 et 200 travées : plus de 20 fois moins d'évaluations, moins de deux fois plus de travail pour deux fois plus de travées, erreur < 1e-5 à n = 64 et < 1e-7 à 256 ; relief à pôles alternés : < 1e-5 à n = 512 |
| `volume_about_a_point_of_the_shell` | boîte cousue exactement, en 0, autour de 0, à 1e3 et à 1e5 de l'origine : `signed_volume` égal au volume à 1e-12 près, égal à la somme des faces autour de l'origine à l'arrondi près (au bit quand la boîte contient l'origine), et jamais moins juste qu'elle (à 1e5 : 2e-13 contre 3e-8) |
| `orientation_of_thin_plates_with_a_fine_relief` | plaque de 1 × 1 × 1e-2 à dessus bicubique de 160 travées, pôles alternés de ± 1,5e-2 (cas de la revue) : `Bounded` égal à l'exact, signe juste ; `make_solid` la garde vers l'extérieur, `check` ok puis, retournée, `SolidNotOutward` ; `fuse` avec une boîte disjointe : 2 solides, `check` ok. La même à 58 travées avec `make_solid(…, 32)` (k = 2). Six reliefs (périodes 2, 3, 4, croisés, sinus), 20 et 58 travées, amplitudes 0,3 et 2,5 fois l'épaisseur, n de 16 à 128 : aucun signe faux. Plaque de 1e-3 à relief de 0,1 fois l'épaisseur : la garde passe, l'erreur estimée dépasse le huitième du volume, le signe vient de l'exact |
| `relief_does_not_depend_on_the_knots` | les faces B-spline des deux pieds d'aube, telles quelles puis portées à 60 travées dans chaque sens par insertion de nœuds : même pente manquée (à moins d'un facteur 2 près, par les points de mesure), garde passée dans les deux cas, erreur de `Bounded` sous l'estimation, signe juste |
| `orientation_of_thin_rational_plates` | plaque mince inclinée, faces rationnelles, poids de 1 à 46 le long de u (cas de la troisième vérification) : la garde garde les nœuds, `make_solid` la garde vers l'extérieur, `check` ok ; pente identique quand tous les poids sont multipliés par 7, et pour une surface polynomiale écrite en rationnelle de poids 1 ; poids jusqu'à 100 dans chaque sens (montée, creux, bosse étroite), paramétrage droit et cisaillé, reliefs de 0,3 et 2,5 fois l'épaisseur, n de 16 à 128 : aucun signe faux |
| `orientation_of_shells_with_many_knots` | boîte à 1e3 de l'origine, faces à 60 × 60 travées, cousue vers l'intérieur : volumes exact et borné de −1 ; `make_solid` la retourne, `check` voit un solide vers l'extérieur puis, retourné, `SolidNotOutward` ; `make_solid` et `check` font chacun plus de 20 fois moins d'évaluations que l'intégrale exacte |

### 9.6 Points validés

1. `VolumeAccuracy` (`Exact` par défaut, `Bounded` sur demande), en C++ et en Python
   (`brep.VolumeAccuracy`, argument `accuracy` de `brep.signed_volume`) : une
   énumération, comme en C++.
2. Le critère de `detail::volume_sign` (§ 9.3), tel quel, et son emploi par
   `make_solid` et par `check`. `check` ne prend pas d'option pour forcer l'exact.
3. `signed_volume` en `Exact` autour d'un point lié au shell (§ 9.7).
4. `boolean` et `sweep` : le signe ou l'ordre seuls par le calcul léger (§ 9.7).

### 9.7 Le point d'intégration ; `boolean` et `sweep`

**Le point `x0`.** `signed_volume` intègre, en `Exact` comme en `Bounded`, autour
du point de la boîte des sommets du shell le plus proche de l'origine : l'origine
elle-même quand la boîte la contient. Le bras de levier des écarts de fermeture est
alors au plus la diagonale de cette boîte, au lieu de la distance à l'origine.
`detail::volume_sign` prend le même point, y compris pour son repli exact.

Trois points ont été essayés :

| Point | Suites | Bord d'attaque, exact |
|---|---|---|
| un sommet du shell | — | 99,02591 |
| centre des sommets | 3 vérifications hors seuil : un tore partiel lu d'un fichier à 2,7e-9 de sa forme close (seuil 1e-13 ; 4e-14 autour de l'origine), deux exemples de la documentation sur les congés à 4,5e-8 (seuil 1e-9) | 99,02664 |
| point de la boîte le plus proche de l'origine (retenu) | toutes les vérifications passent, aucun seuil touché | 99,02481 |

Le point retenu ne change rien aux shells qui entourent l'origine : la plupart des
cas des suites, construits autour d'elle, gardent leurs valeurs au bit près.
Les trois points se valent devant l'écart de fermeture, à 2e-5 près sur le bord
d'attaque. Le centre des sommets décale des volumes comparés à des formes closes
sans les rendre plus justes : sur le tore partiel, l'erreur de quadrature dépend du
point.

**Ampleur sur les suites** (ctest et pytest complets, chaque appel de
`signed_volume` comparé à sa valeur autour de l'origine) :

- 412 cas de test appellent `signed_volume` ; 143 voient au moins une valeur
  changer.
- Écart relatif le plus grand :

  | Écart relatif | Cas |
  |---|---|
  | > 1e-15 | 65 |
  | > 1e-12 | 52 |
  | > 1e-9 | 37 |
  | > 1e-6 | 16 |
  | > 1e-3 | 8 |

- Les 8 cas au-delà de 1e-3 sont tous des appels `Bounded` à n = 64, par le
  classement de `sweep` : des estimations grossières, de 0,4 % à 7 %, sur des tubes
  et des congés pleins pliés. Ce ne sont pas des valeurs rendues.
- En `Exact`, les plus grands écarts (2e-5 à 5e-4) sont sur des shells approchés, de
  congés et de balayages, ou lus d'un fichier : leurs faces ne se rejoignent qu'à
  leur déviation près.
- Aucune vérification des suites ne change d'issue.

**`boolean`**, cas par cas :

- le sens de chaque shell du résultat (solide ou cavité) et le refus d'un volume nul
  (`ZeroVolume`) : le signe seul, par `detail::volume_sign` ;
- le choix du solide qui reçoit une cavité, le plus petit qui la contient : une
  comparaison de volumes, donc l'exact. Il n'est calculé que s'il y a des cavités, et
  une fois par solide.

**`sweep`** (une face à trous balayée d'un tour complet, les trous en cavités du
plus grand shell) : l'ordre seul, d'abord en `Bounded`. Les estimations des suites
s'écartent jusqu'à 7 % de l'exact, sur des tubes pliés. Si les deux plus grandes sont
à moins d'un huitième l'une de l'autre, l'ordre est repris en `Exact`.

Les résultats des booléens et des balayages sont inchangés sur les suites.

### 9.8 Garde de relief, erreur estimée, gain de travail

**Le défaut.** `Bounded` écartait les nœuds de toute face qui en avait plus que `k`
par intervalle, que la surface soit lisse ou non. Sur un relief plus fin qu'un
panneau, les 10 points de Gauss d'un panneau échantillonnent des dizaines d'ondes :
l'estimation peut être de signe faux, et deux découpages emboîtés se trompent de
la même façon (§ 9.3).

**La garde** (`detail::RowRelief`, `surface_shape`, `merged_spans`) mesure ce que la
règle manque. Pour chaque rangée de pôles (en u, puis en v), sur chaque panneau :

- la dérivée première est comparée au polynôme de degré 9 qui passe par ses valeurs en
  10 points du panneau ;
- l'écart est pris aux nœuds du panneau et en 3 points entre deux nœuds ;
- le plus grand écart, rapporté à la plus grande dérivée du panneau, est la **pente
  manquée**. Elle doit rester sous 2e-2 (`missed_slope_max`), soit une normale fausse
  d'environ 1 degré.

Les **plis** (nœud où la dérivée première saute) restent des coupures : les panneaux y
sont coupés aussi. Une surface refusée garde tous ses nœuds, et son intégrale est
exacte. Une pcurve se mesure de même, dans la boîte (u, v) de la face.

**Surfaces rationnelles** (`RowRelief::add_rational`). Chaque rangée est mesurée sur sa
géométrie : la dérivée de la courbe C = P / w, C' = (P' − C w') / w, et celle de
`e` ln w, où `e` est la taille du réseau (plus grande distance d'un pôle au premier).
Le second terme compte les poids d'une rangée à l'autre, qui déplacent les
iso-courbes entre les rangées. L'écart est rapporté à la plus grande |C'| du panneau.
Un poids nul ou négatif garde les nœuds. Les pcurves rationnelles se mesurent de même.
La mesure ne change pas quand tous les poids sont multipliés par un même nombre, et une
surface polynomiale écrite en rationnelle de poids 1 donne la même pente (testé).

Cette mesure porte sur la fonction et non sur ses nœuds : insérer des nœuds ne fait
qu'ajouter des points de mesure. **La garde précédente** (variation du polygone du
second hodographe, 4 fois sa norme au plus sur une fenêtre d'un panneau) en dépendait :
elle ne comptait que les points de contrôle situés dans la fenêtre. Sur la face
rationnelle du pied d'aube (20 nœuds distincts en v, tous simples à l'intérieur), la
dérivée seconde varie irrégulièrement d'une travée à l'autre. Avec peu de nœuds, les
fenêtres en coupaient une partie ; une fois des nœuds insérés, elles la voyaient
entière, et la même face était refusée. Compter autrement les nœuds doubles n'y
changeait rien : cette face n'en a pas. Pente manquée à k = 4 :

| Face rationnelle | nœuds d'origine | 30 travées | 60 travées | 90 travées |
|---|---|---|---|---|
| bord de fuite (1 × 19 travées) | 6,3e-4 | 6,3e-4 | 6,3e-4 | 6,4e-4 |
| bord d'attaque (1 × 29 travées) | 1,28e-2 | 1,28e-2 | 1,33e-2 | 1,34e-2 |

**L'erreur estimée** (`detail::LeftOut::volume`). Pour une face dont des nœuds ont
été écartés : (pente manquée de la surface + celle des pcurves) × (1/3) ∬ |S − x0|
|Su| |Sv| du dv. Le produit |Su| |Sv|, et non |Su × Sv| : une pente manquée le long
de u déplace la normale d'elle-même fois |Su| |Sv|, quel que soit l'angle entre Su et
Sv. Avec |Su × Sv|, un paramétrage oblique sous-estimait l'erreur. `volume_sign` ne prend un signe borné que si leur somme sur le shell
reste sous le huitième du volume estimé. C'est elle qui protège les solides minces :
la garde seule est relative à la face et ne sait rien de l'épaisseur. Elle ne voit pas
non plus une face plus étroite que son relief (§ 9.9).

- Erreur réelle rapportée à l'erreur estimée, sur 6 730 faces de plaques (7 motifs,
  nœuds simples et doubles, 12 à 60 travées, amplitudes de 3e-6 à 1e-3, n de 32 à
  128) : médiane 2,5e-4, 9e-2 au 99e centile, 0,14 au plus **sur ce balayage**. Ce
  n'est pas une borne : la vérification a mesuré 0,53 sur une plaque polynomiale non
  cisaillée (N = 69, n = 65). Le seuil du huitième garde une marge de 15 sur ce cas,
  et non de 57.
- Sur les pieds d'aube, l'erreur estimée vaut au plus 1,7e-2 fois le volume : le mode
  borné suffit.

**Le gain de travail.** Écarter peu de nœuds coûte plus cher que de les garder, car le
signe demande deux estimations. Le bord d'attaque avec ses nœuds d'origine était ainsi
lu plus lentement que sur master (59 ms contre 43) : sa face refusée, à coût exact,
était intégrée trois fois. Les nœuds ne sont plus écartés que si le travail estimé est
divisé par 3 au moins ; sinon la face est intégrée exactement, une seule fois. Le
travail est estimé d'avance, d'après le nombre de travées et de nœuds dans la boîte de
la face. Si l'erreur estimée renvoie ensuite à l'exact, le surcoût est d'un tiers au
plus sur ces faces.

**La seconde estimation.** Elle se fait sur `k − 1` panneaux (3 pour k = 2), sans
coupure commune avec `k` à l'intérieur d'un intervalle, sur les seules faces dont
des nœuds ont été écartés, que ce soient ceux de la surface ou d'une pcurve. L'accord
est jugé sur la somme des écarts face par face. `k + 1` a été essayé d'abord : aussi
sûr sur le balayage, mais plus coûteux que la première estimation (le coût des tables
croît comme k²).

**Balayages** (sondes hors dépôt), signe comparé à celui de l'intégrale exacte :

| Balayage | Signes | Faux |
|---|---|---|
| Plaque de 1 × 1 × h, dessus bicubique de N × N travées. 8 motifs (période 2 en u, en v ; 3 ; 4 ; damier ; sinus croisés ; 6 ; pseudo-aléatoire), N de 20 à 200, amplitudes de 0,3, 1,5 et 2,5 h, h de 1e-2 et 1e-3, à l'origine et à 1e3, n de 16 à 128 | 10 752 | **0** |
| La même, mêmes motifs, à nœuds doubles ou triples en série, ou rationnelle à poids alternés (1 ± 1e-3, 5e-2, 0,3) ; N de 7 à 58, amplitudes de 0,03 à 2,5 h | 23 040 | **0** |
| Plaque mince inclinée, dessus et dessous rationnels (§ 9.9) : poids de rapport 1, 10, 46 et 100 le long de u et 1, 10 et 100 le long de v (montée, descente, creux, bosse étroite, tirage par pôle), paramétrage droit ou cisaillé (x + 0,9 y, x + 3 y), 4 reliefs, amplitudes de 0,3, 1 et 2,5 h, h de 5e-3 et 1e-3, N de 16, 40 et 72, n de 16 à 128 | 44 352 | **0** |
| Plaque courbée (z = C x², C jusqu'à 1e6), avec ou sans pli à x = 0,5, relief contre le pli sur une bande de 0,02 à 0,5, paramétrage accéléré ou non, N de 64 et 160, n de 16 à 128 | 5 376 | **0** |

**Mesures.** Les fichiers se construisent ainsi, à partir des deux pieds d'aube des tests
(`tests/in/blade_root_trailing_edge.json` et `blade_root_leading_edge.json`) :

- « nœuds d'origine » : le modèle, écrit par `step::write_step` ;
- « 60 travées » : dans chacune de ses 4 faces B-spline (dont une rationnelle), en u
  puis en v, un nœud simple est inséré au milieu de la plus grande travée (la première,
  à égalité), jusqu'à 60 travées dans ce sens (`insertKnotU`, `insertKnotV`). La
  géométrie ne change pas. Le modèle est écrit de même.

Lecture par `step::read_step_file`, meilleure de 7, machine au repos, `-O2`, les trois
versions compilées avec les mêmes options :

| Fichier | master | 67a64435 | maintenant | gain sur master |
|---|---|---|---|---|
| bord de fuite, nœuds d'origine | 26,8 ms | 15,0 ms | 15,6 ms | 1,7 fois |
| bord de fuite, 60 travées | 846 ms | 499 ms | 41,2 ms | 20 fois |
| bord d'attaque, nœuds d'origine | 43,0 ms | 59,1 ms | 26,2 ms | 1,6 fois |
| bord d'attaque, 60 travées | 690 ms | 485 ms | 61,0 ms | 11 fois |

Là où les faces ont peu de nœuds, elles sont intégrées exactement, une fois, comme sur
master : le gain y est faible.

`face_volume_integral` en `Exact` (le défaut) est inchangé au bit près.

### 9.9 Surfaces rationnelles à poids très variables

**Le défaut** (troisième vérification). Une plaque mince rationnelle, aux poids de 1 à 46
le long de u, recevait un volume borné de signe faux : `make_solid` la retournait et
`check` l'acceptait. La garde mesurait les pôles homogènes (w P). Là où le poids est
petit, un relief géométrique réel y a une petite amplitude, rapportée à la dérivée des
zones de grand poids. La pente manquée et l'erreur estimée étaient sous-évaluées.

**Cause vérifiée.** Pour un même relief de pôles, la pente manquée mesurée sur les pôles
homogènes décroît avec le rapport des poids (k = 4) :

| Rapport des poids | 1 | 3,2 | 10 | 46 | 100 |
|---|---|---|---|---|---|
| pôles homogènes | 0,65 | 0,11 | 1,7e-2 | 2,1e-3 | 1,7e-3 |
| pôles géométriques | 0,65 | 0,65 | 0,65 | 0,65 | 0,65 |

La sous-estimation atteint 300 à un rapport de 46, bien plus que le rapport lui-même :
multiplier la pente par max(w) / min(w) n'en fait pas une borne.

**Correction.** La pente d'une rangée rationnelle est prise sur sa géométrie (§ 9.8,
« Surfaces rationnelles »), et l'erreur estimée sur |Su| |Sv|. Les surfaces polynomiales
ne changent pas : leur garde, leur intégrale et leur signe sont les mêmes. Les faces
rationnelles des deux pieds d'aube ont des poids constants par rangée : même pente
manquée, au chiffre près, avant et après.

**Balayage** (tableau du § 9.8, dernière ligne) : 44 352 signes, aucun faux. L'erreur
réelle y vaut au plus 0,81 fois l'erreur estimée : c'est le maximum de ce balayage, pas
une borne. 1 008 plaques ne se cousent pas (relief alterné égal à l'épaisseur : le dessus
touche le dessous) et ne comptent pas.

**Limite : une face plus étroite que son relief.** La quatrième vérification a mesuré un
rapport de 22 sur une face latérale réglée, large de l'épaisseur, dont le bord porte le
relief. La garde y mesure la pente le long de la bande, rapportée à sa longueur : elle
reste petite. L'erreur vient de la largeur de la bande, qui varie avec le relief et
qu'il faut rapporter à l'épaisseur. Ce défaut ne vient pas des poids : il existe aussi
en polynomial, avant cette correction. Il n'a retourné aucun signe : l'erreur reste une
fraction de l'intégrale de la bande, elle-même de l'ordre du volume, et la vérification
n'a pas dépassé une erreur de 5 à 7 % du volume. Faire porter à l'erreur estimée la
variation de la largeur d'une face réglée reste à faire.

**Temps de lecture** après correction (meilleur de 9, deux séries, même ordre de grandeur
que le tableau du § 9.8) : 15,1, 41,2, 26,0 et 59,9 ms pour les quatre fichiers, contre
26,0, 828, 42,1 et 673 ms sur master. Aucun n'est plus lent que sur master.

