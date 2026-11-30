# Résultats faux sans refus et robustesse aux grandes échelles : booléen sur une face hors de sa boîte, chanfrein au-delà de l'axe, paramètres au bout de leur intervalle

| | |
|---|---|
| PR | branche `fix/brep-silent-wrong-results` (sur master 1f75993) |
| Origine | relecture de la PR 263 (issue #260), constat « important » ; rapport d'usage de la documentation sur master 1f75993 (défauts 1, 4, 7, 8, 9) ; relecture de la PR 6 du palier 8 (afecb90), défauts antérieurs A1 et A2, et D3 de la relecture de 87401b0 (ajout du 30 nov. 2026) |
| Fichiers | `gbs/gbsconstants.h` (`onto_parameter_bounds`), `gbs/bscurve.h`, `gbs/bssurf.h`, `gbs/curvetrimmed.h`, `tests/tests_brep_boolean.cpp`, `gbs-brep/closure.h` (`detail::beyond_bounds`), `gbs-brep/builders.h` (`detail::grown_surface`, échantillonnage d'`unbounded_box`), `gbs-brep/section.h` (`section_detail::refuse_beyond_bounds`, les deux `section`), `gbs-brep/split.h`, `gbs-brep/thick.h` (refus de la section propagé), `gbs-brep/boolean.h`, `gbs-io/brep_json.h` (`Reader::grow_boxes`, en-tête), `gbs-brep/fillet.h` (`contact_pcurve`, `chamfer_law`), `gbs-brep/model.h` et `gbs-brep/full_round.h` (commentaires d'en-tête), `tests/tests_io_brep_json.cpp`, `tests/tests_brep_fillet.cpp`, `python/tests/test_brep_json.py`, `python/tests/test_brep_ops.py`, `News.md`, `docs/sources/design/brep8_pr05_full_round_seam.md` (statut validé), cette note |
| Statut | § 9 validé (30 nov. 2026) ; § 9 bis à valider (ajout du 30 nov. 2026 : grandes échelles) ; relectures de d4d7aac et de 87401b0 traitées (§ 10, § 10 bis) |

## 1. Objectif

Deux opérations donnaient un résultat faux sans rien dire, `check` passant sur le
résultat. Elles refusent maintenant (ou donnent le bon résultat), avec un message
qui dit quoi faire. Aucune API ne change : seulement des refus à la place de
résultats faux, et des commentaires d'en-tête accordés au comportement.

Ajout du 30 nov. 2026 (§ 3 bis) : à l'échelle 1000, un paramètre calculé
quelques ulp au-delà du bout de son intervalle faisait lever l'évaluation d'une
B-spline ; un congé était refusé (A1) et un booléen laissait échapper
l'exception (A2, D3). Ils se construisent maintenant.

## 2. Booléen sur une face qui sort de la boîte de sa surface

### 2.1 Le défaut

Avant la PR 263, `make_face` laissait à un plan (à un cylindre, à un cône dans sa
direction ouverte) la boîte donnée, même quand le contour en sortait par des arêtes
B-spline. La PR 263 grandit cette boîte à la construction, mais un modèle écrit
avant elle en JSON et relu garde la boîte d'origine. Sur une telle face :

- `face_uv_box` borne la boîte du contour par celle de la surface ; l'intersection
  surface-surface de la section n'est cherchée que dans cette boîte, et ce qui
  traverse la face au-delà n'est jamais trouvé ;
- `in_face` classe dehors tout point hors de la boîte ;
- `coincident.h` traite `BeyondBounds` comme « pas une coupe ».

Reproduction de la relecture : une dalle 2 × 1 × 1 dont les plans du dessous et du
dessus ont la boîte [0, 1]², percée d'un poteau de rayon 0,2 en (1,5 ; 0,5) :
`cut` « réussi », `check` ok, volume 2,0 au lieu de 1,874336294.

### 2.2 Correctifs

1. **À la lecture JSON** (`grow_boxes`, en fin de lecture) : une face dont le
   contour sort de la boîte de sa surface (`detail::beyond_bounds`, ci-dessous)
   reçoit, si cette surface est un plan, un cylindre ou un cône, la copie à la
   boîte que lui donnerait `make_face` (`detail::grown_surface`, sur le même
   `detail::unbounded_box` : la règle de `make_face`, un dixième de l'étendue du
   contour de plus de chaque côté, comme le lecteur STEP). Une face de bornes
   naturelles ainsi grandie n'est plus de bornes naturelles : avec la marge, sa
   boîte n'est plus la face ; ses fils la bornent (§ 10, M3). Les
   autres faces, et toutes celles des fichiers écrits depuis la PR 263, restent
   telles qu'écrites : la relecture d'un fichier récent reste `brep::equal` au
   modèle écrit (testé). Une face aux identifiants morts, ou dont la géométrie ne
   s'évalue pas, est laissée telle quelle (`check` le dira), la lecture ne lève
   toujours pas d'exception.
2. **Au booléen, à la section, à la découpe et au décalage** : avant tout travail,
   `fuse`, `cut`, `common`, les deux `section`, les deux `split`, `offset_solid` et
   `make_thick` refusent un opérande qui a une telle face : `BuildErrc::EdgeOffSurface`, la face nommée, le message au
   nom de l'opération appelée (« split: the box of the surface of a face does not
   cover its boundary… »). Le conseil dépend de ce que fait la relecture :
   - un plan, un cylindre ou un cône qui ne sort de sa boîte que dans ses
     directions ouvertes (la relecture le répare) : « read the model again with
     read_brep, which grows it, or build the shape again (the face with make_face,
     which grows it) » ; vérifié, le même modèle relu est coupé, découpé, décalé et
     évidé juste (C++ et Python) ;
   - une autre face (direction fermée d'un cylindre, sphère, B-spline, cône au-delà
     de son sommet) : « build the shape again, the face on a surface whose box
     covers its boundary (make_face does not grow a closed direction, a sphere, a
     torus or a B-spline) » ; vérifié, la relecture donne le même refus (§ 10, M4).
     La face d'un solide ne se remplace pas seule (`make_wire` sur ses arêtes
     refuse la couture donnée deux fois) : c'est la forme qu'on reconstruit (§ 10
     de la relecture de 87401b0, m2).

`detail::beyond_bounds(m, f)` dit vrai dès qu'un point d'une pcourbe sort de la
boîte de la surface de plus de 10⁻⁵ de son étendue, la bande que
`value_onto_bounds` ramène déjà sur le bord pour `check` :
- une pcourbe B-spline non rationnelle dont tous les pôles sont dans la boîte y
  est (le polygone de contrôle la contient) : c'est certain, sans échantillon ;
- sinon, 33 points par co-arête (dans le domaine de la pcourbe) et, pour une
  B-spline, ses nœuds et 4 points dans chaque intervalle sur l'arête (§ 10, M1).

Coût mesuré par la relecture : 4,3 ms pour 12 000 faces et 21 000 co-arêtes.

### 2.3 Pourquoi un refus en amont plutôt qu'au moment de la courbe ignorée

La courbe manquée n'existe jamais : l'intersection n'est pas cherchée au-delà de
la boîte. Il n'y a donc pas de « courbe de coupe qui sort de la boîte » à repérer
au moment de l'ignorer ; ce qui est faux, c'est la face elle-même, que l'on peut
reconnaître avant de commencer. Sur une face valide (contour dans la boîte), une
arête coïncidente qui sort de la boîte après le découpage de l'étape 1 de
`coincident.h` est entièrement hors de la face : l'ignorer est juste. Le refus en
amont garantit cette précondition, et ne refuse donc aucun cas légitime.

**Mesure** : la suite complète a tourné avec une sonde (variable d'environnement,
retirée avant le commit) qui signalait, au lieu de refuser, chaque face hors de sa
boîte vue par un booléen, une section ou un `check` : aucune dans toute la suite
(ctest 1059 cas), en dehors du nouveau test. Refaite après la relecture avec
l'échantillonnage des nœuds, par `check` sur toute la suite ctest et pytest
(§ 6) : aucune face signalée hors des nouveaux tests. Aucun cas existant ne
change de résultat.

### 2.4 Ce qui n'est pas couvert

- `check` ne signale pas une telle face (pas de nouvel `Issue` : ce serait une
  addition à l'énumération publique) ; voir § 9, point 2.
- `split` passe par la section et refuse aussi, sous son nom ; sur master il
  découpait la dalle à la boîte trop petite en 8 faces au lieu de 10, sans erreur
  (relecture, I1) : un résultat faux de plus corrigé.
- `offset_solid` et `make_thick` refusent à l'entrée, sous leur nom. Sur master
  ils refusaient déjà la dalle, mais avec « no branch of the intersection of the
  offsets joins the vertices of an edge », qui ne disait pas la cause. Leur
  contrôle d'auto-intersection par la section prend aussi un refus de la section
  pour un refus, plus pour « pas d'intersection » (§ 10, M5). Les congés entre faces et l'avalement d'une poche
  (`face_blend.h`, `blend.h`) lisent un refus de la section comme « pas avalé » :
  le côté prudent, inchangé.
- Les autres opérations qui travaillent dans `face_uv_box` (congés) ne refusent
  pas une telle face ; elles ne la rencontrent que sur un modèle construit à la
  main, la lecture JSON la corrigeant désormais. Le lecteur STEP passe par
  `make_face_use` et n'est pas concerné ; le lecteur IGES n'ajoute pas de faces
  BREP.
- Un cône dont la boîte du fichier dépasse son sommet garde cette boîte à la
  relecture (règle de `make_face` antérieure à cette PR, `builders.h`) ; `check`
  ok, volume juste dans le cas essayé par la relecture (M6, non traité).

## 3. Chanfrein au-delà du centre de courbure de l'arête

### 3.1 Le défaut

Le cercle du haut d'un poteau de rayon 0,5 chanfreiné à d : le contact sur le
disque est le cercle de rayon 0,5 − d. Le pied du contact (`foot`) est cherché sur
le plan prolongé : à d = 0,5 il tombe au centre, au-delà il repasse de l'autre
côté, et le chanfrein était construit, `check` ok, le volume faux (1,2·10⁻² d'écart
à 0,5 ; à 1,0, le cylindre gardé entier). Le congé, lui, refuse (courbure du
cylindre).

### 3.2 Correctif

Dans `contact_pcurve`, pour un chanfrein seulement (paramètre `asked`, NaN pour
les autres appelants : la graine du congé à corde constante n'est pas touchée), aux
stations du contact sur l'arête (stations et milieux de la dernière passe), le
taux d'avance du contact le long de l'arête :

r(t) = 1 − (C − e)·e″ / |e′|², où C − e est normal à e′.

r ≤ 10⁻⁶ en une station : refus `NonGeneric`, `RefusalReason::TooLarge`, l'arête
et la face nommées, message « the contact on a face folds past the centre of
curvature of the edge (the distance is not below the radius of curvature of the
edge in that face) ». La limite : les distances multipliées par λ donnent
r = 1 − λ(1 − r), nul pour λ = 1 / (1 − r) ; `BuildError::limit` = `asked` / (1 − r)
à la station du plus petit r. Exacte sur un plan (0,5 sur le poteau, à 10⁻⁶ près
dans le test), une borne ailleurs, comme la limite de courbure du congé.

`asked`, la distance dont la limite est donnée :

| appel | distance dont la limite est donnée |
|---|---|
| `chamfer(m, s, edges, d)` | d |
| deux distances (`f`, d1, d2), une face par arête | celle de la face nommée dans le refus |
| `chamfer_angle(f, d1, angle)` | d1, même quand le pli est sur l'autre face (d2 = d1 tan(angle) entre plans à angle droit) |
| une loi | la plus grande valeur de la loi |

Vérifié : 0,999 × limite est construit avec le volume attendu à 10⁻⁶ (le poteau
symétrique ; `chamfer_angle` à 0,28 sous la limite 0,5 / tan 60° = 0,2887).

## 3 bis. Paramètres au bout de leur intervalle, aux grandes échelles

### 3 bis.1 Le défaut

Une B-spline (courbe, surface, courbe restreinte) refusait d'évaluer un paramètre
au-delà de ses bornes de plus de `knot_eps` = 2,2·10⁻¹⁴, une valeur **absolue**.
Or les paramètres sont souvent calculés : a + (b − a)·k / n avec k = n, ou
u₁ + u₂ − t pour une co-arête inversée. À la grandeur 1000, l'arrondi de ces
calculs vaut plusieurs ulp, 1,1·10⁻¹³ chacun : le paramètre sort des bornes, et
l'évaluation lève `OutOfBoundsCurveEval`.
- **A1** (relecture de la PR 6) : une nervure à dépouille de 0,5° à l'échelle
  1000, ses arêtes du haut congées : refus « Curve eval -0.000000 out of bounds
  [0, 1000.038] » (`check` → `uv_polygon_adaptive` → `coedge_uv`, u = −1,1·10⁻¹³).
- **A2** : une plaque et une nervure en stade fusionnées, un bloc et une rainure
  de clavette coupés, à l'échelle 1000 : l'exception « Curve eval 1000.000001
  out of bounds » sortait de `fuse` et de `cut`
  (`intersect_detail::fit_primitive_pcurve`, la pcourbe d'une ligne
  d'intersection vérifiée en a + (b − a)·1000 / 1000).
- **D3** (relecture de 87401b0) : une plaque à pointe étroite coupée par un
  poteau, à l'échelle 1000 : même exception, même cause.

### 3 bis.2 Correctif

La cause est la tolérance absolue, pas un appel en particulier : il y a des
dizaines d'échantillonnages de la forme a + (b − a)·k / n dans gbs et gbs-brep, et
corriger chacun laisserait les suivants. `onto_parameter_bounds(u, a, b)`
(`gbsconstants.h`), appelée par `value` et `derivatives` des courbes B-spline
(rationnelles ou non), de `CurveTrimmed` et des surfaces B-spline :
- u à moins de `knot_eps` des bornes : tel quel, comme avant (rien ne change pour
  ce qui s'évaluait déjà) ;
- au-delà, d'au plus `knot_eps` fois la grandeur des bornes (max(1, |a|, |b|)) :
  ramené sur la borne la plus proche (l'évaluation à la borne même) ;
- plus loin : l'exception, comme avant. Un paramètre réellement hors de
  l'intervalle n'est pas masqué : la bande vaut 100 ulp relatifs.

La fonction rend un `std::optional<T>` : vide pour un refus, l'appelant lève
(`if (auto w = …) u = *w; else throw …`). Elle n'a ni valeur sentinelle ni test
qu'une compilation en `-ffast-math` plierait : la première version rendait un NaN
pour « refusé », et sous `-ffast-math` le test `w != w` disparaissait, tout
paramètre étant alors évalué, souvent sur la mauvaise borne (relecture de
5a7cf7a, § 10 ter, I1). Le test d'appartenance s'écrit
`!(u < a − knot_eps) && !(u > b + knot_eps)` : un u NaN y passe, évalué comme
avant, sans test de NaN. Une cible de test à part, `tests_parameter_bounds_fast_math`
(`-ffast-math` sur clang et GCC, `/fp:fast` sur MSVC), le vérifie.

Couvert : toutes les évaluations de ces classes, donc A1, A2 et D3 et les autres
échantillonnages de même forme ; et, avec la même fonction, les opérations qui
reçoivent un paramètre que ces évaluations acceptent (§ 10 ter, M2) : `isoU` et
`isoV` d'une surface (le paramètre ramené avant l'insertion de nœud), les
paramètres imposés d'un loft (`bssbuild.h`), les bornes d'une arête
(`make_edge`, les deux formes : ramenées sur celles de la courbe) et le contrôle
`PCurveRangeMismatch` de `check`. Le message de l'exception donne les valeurs sous
leur forme exacte la plus courte (`std::format`), où le dépassement se voit
(« 1000.00000000003 out of bounds [ 0 , 1000 ] » au lieu de « 1000.000000 … »).
Non couverts, et pourquoi :
- les autres classes de courbes (primitives, composites) ne bornent pas leur
  paramètre de cette façon ;
- les comparaisons de nœuds à `knot_eps` (`knotsfunctions.ixx`,
  `basisfunctions.ixx`, `bsctools.h`, `bsstools.h`, `curvescheck.h`,
  `bscanalysis.h`) comparent deux nœuds ou deux bornes entre eux, pas un
  paramètre à un intervalle ; `bsctools.h` et `curvebreaks.h` sont déjà relatives ;
- `to_nurbs.h:197` (rogner une B-spline sur [a, b] quand l'intervalle diffère) et
  `brep_json.h:277` (nœuds qui couvrent un intervalle, à la lecture) : un écart de
  quelques ulp y coûte au plus un rognage exact ou une écriture sous une autre
  forme, pas un refus ni un résultat faux.

**Mesure** : la suite complète a tourné avec une sonde (retirée avant le commit)
qui signale chaque paramètre ramené sur une borne. ctest : les deux tests
nouveaux, et un seul test existant,
`tests_brep_fillet.contacts_leaving_a_bspline_face` (98 paramètres, de 4·10⁻¹⁴
au-delà de bornes comme 3,2 : la recherche par bissection d'un contact qui
quitte sa face, « a hair past the bounds »). Ses 48 congés et chanfreins,
comparés avec et sans la bande relative : 47 volumes identiques, un différent de
2,6·10⁻¹⁶ en relatif (le congé de rayon 0,2 de l'arête 15 : 3,4738642981693433
contre 3,4738642981693424), mêmes nombres de faces et d'arêtes, `check` ok. pytest : aucun paramètre ramené. Aucun résultat des
suites existantes ne change.

### 3 bis.3 Ce qui reste

- La rainure de clavette (un bloc et un stade coupés) est refusée à certaines
  échelles, à la tolérance par défaut : 800, 1000, 1010 et 1500 (« a section
  edge does not split a face »), 5000 (« singular or incomplete intersection ») ;
  construite au volume exact aux 21 autres échelles essayées de 1 à 100 000 (dont
  999 et 3000, dans le test). À l'échelle 1000, le refus n'est pas monotone en
  tolérance (10⁻⁵, 3·10⁻⁶, 5·10⁻⁷ et 10⁻⁷ construits, 2·10⁻⁷ refusé), et l'échelle 1
  avec une tolérance de 10⁻⁹ est construite : une coïncidence numérique propre à
  certaines valeurs, non le rapport de la tolérance à la taille. Défaut antérieur :
  à ces échelles, l'exception le masquait avant cette PR. Le refus est propre
  (modèle inchangé). Limite connue, non traitée ici (cause probable, non
  confirmée : l'extrémité d'une arête de section à la jonction tangente d'une
  ligne et d'un arc du stade).
- Une exception d'évaluation qui traverserait encore un booléen n'y est pas
  convertie en refus : § 9 bis, point 6.

## 4. Textes d'en-tête (rapport d'usage, défauts 4, 7, 8, 9)

- `BuildError::limit` (`model.h`) : la limite est **exclusive** ; à la limite même,
  l'opération refuse (souvent pour une autre raison) ; une borne, pas une
  promesse ; une interface prend une marge (0,999). Le comportement ne change pas.
  `RefusalReason::Curvature` et `TooLarge` accordés.
- « Le modèle tel qu'il était » (`StopRequested`, `BuildErrc::Cancelled`) : les
  mêmes entités vivantes ; les tables gardent les entrées ajoutées puis effacées,
  `brep::equal` à une copie prise avant l'appel est faux tant que `compact()`
  n'a pas été appelé sur les deux (testé : faux, puis vrai après `compact`).
- `fillet_full_round` : les coutures à des stations différentes (la couture du
  second côté déplacée sur la copie, `full_round_geometry` refuse toujours) et le
  refus « not a band » avec son conseil.
- `News.md` : le maillage du cône de révolution qui change avec la PR 266 (rayon
  1, hauteur 2) : 208 triangles aux options par défaut, 84 à une flèche de 10⁻²,
  quelle que soit la construction ; avant, nettement plus, et selon la
  construction (ordre des sommets du profil, sens de son plan), sans chiffre
  unique à donner (§ 10, M2).

Non traités, décisions de l'auteur en attente : défauts 2, 3, 5 (au-delà du
commentaire), 6 du rapport.

## 5. Ce qui change pour un appelant

| opération | avant | maintenant |
|---|---|---|
| `read_brep` d'un fichier écrit avant la PR 263, face plane, cylindrique ou conique hors de sa boîte | relue telle quelle | boîte grandie (copie de la surface) ; seul cas où la relecture n'est pas `brep::equal` à l'écrit |
| `fuse` / `cut` / `common`, `section`, `split`, sur un tel modèle (construit à la main, ou une face que la relecture ne répare pas) | résultat faux possible (`split` : 8 faces au lieu de 10 sur la dalle) | refus `EdgeOffSurface`, face nommée, au nom de l'opération, avec le conseil qui s'applique |
| `offset_solid`, `make_thick` sur un tel modèle | refus « no branch of the intersection of the offsets… » | refus `EdgeOffSurface` à l'entrée, face nommée, à leur nom, avec le conseil |
| `offset_solid`, `make_thick` dont une section de contrôle refuse | contrôle d'auto-intersection sauté | refus, avec le message de la section |
| `chamfer`, `chamfer_angle`, `chamfer_geometry`, distance ≥ rayon de courbure de l'arête dans une face | construit, faux | refus `TooLarge`, avec `limit` |
| une évaluation de B-spline à quelques ulp relatifs au-delà de ses bornes (grandes échelles) | `OutOfBoundsCurveEval` / `OutOfBoundsSurface…Eval`, qui sortait des booléens et faisait refuser les congés | évaluée à la borne |

## 6. Tests

| test | ce qu'il vérifie | échoue sans le correctif |
|---|---|---|
| `tests_io_brep_json.legacy_plane_box_grown_when_read` (25 assertions) | dalle aux plans de boîte [0, 1]² : deux faces repérées, `check` ok ; `cut` et `section` refusés, `EdgeOffSurface`, la face nommée, le conseil `read_brep`, le modèle inchangé ; relue : boîtes grandies (au moins [0, 2] en u), `check` ok, volume 2 − 0,04π à 10⁻⁶ ; un modèle récent relu `brep::equal` | sans la croissance à la lecture : `beyond_bounds` vrai après relecture ; sans le refus : `cut` « réussi » |
| `tests_brep_fillet.chamfer_past_the_axis` (90 assertions) | d = 0,5, 0,51, 0,7, 1,0 refusés, `TooLarge`, limite 0,5, arête et disque nommés, modèle inchangé ; 0,49 et 0,999 × 0,5 construits, volume exact ; deux distances (disque : refusé ; d1 sur le cylindre : construit) ; une face par arête ; `chamfer_angle` depuis le cylindre (limite 0,5 / tan 60°) et depuis le disque ; `chamfer_geometry` ; `equal` faux puis vrai après `compact` | sans le contrôle : 0,5 construit |
| `tests_io_brep_json.legacy_plane_box_split` | `split` de la dalle par x = 1,5 : refus `split: `, face nommée, modèle inchangé ; relue, 10 faces, `check` ok | sans le contrôle propre à `split` : message « section: » |
| `tests_io_brep_json.legacy_natural_face_grown` | côté d'un poteau (bornes naturelles) à boîte v [0, 1] : relu [−0,2 ; 2,2], plus naturel, boîte englobante dans [0, 2], `check` ok, texte stable | sans le correctif : la face reste naturelle |
| `tests_io_brep_json.beyond_bounds_advice` | conseil `read_brep` pour la dalle ; pour un cylindre à boîte d'un demi-tour, l'autre conseil, et le même refus après relecture | conseil `read_brep` toujours : échoue |
| `tests_io_brep_json.beyond_bounds_narrow_bump` | bosse étroite (sonde p10) vue, section refusée ; relue, boîte couvrant la bosse, mêmes arêtes que sur une face à boîte large | sans les nœuds dans `beyond_bounds` : non vue ; sans ceux d'`unbounded_box` : hors boîte après relecture |
| `tests_io_brep_json.legacy_plane_box_offset_and_thick` | `offset_solid` et `make_thick` de la dalle refusés à l'entrée, `EdgeOffSurface`, à leur nom, face nommée, conseil `read_brep`, modèle inchangé ; relue, décalée et évidée aux volumes exacts | sans le contrôle d'entrée : l'ancien refus, d'un autre code |
| `tests_brep_fillet.fillet_at_a_large_scale` | nervure à dépouille de 0,5°, arêtes du haut congées à 0,4 de la demi-largeur, aux échelles 1, 100 et 1000 : construite, `check` ok, volume relatif à l'échelle identique (10⁻⁷ à l'échelle 1, dont la tolérance vaut 10⁻⁶ de la pièce ; 10⁻⁹ entre 100 et 1000) | sans la bande relative : refus à l'échelle 1000 (A1) |
| `tests_brep_boolean.large_scale_parameters` | plaque et nervure fusionnées, bloc et rainure coupés, pointe étroite coupée par un poteau exact, aux échelles 1, 100, 1000 (rainure : 999 et 3000) : construits, `check` ok, volumes relatifs à 10⁻⁸ de ceux de l'échelle 1, et aux formes fermées à 10⁻⁷ | sans la bande relative : l'exception sort de `fuse` (A2) |
| `tests_parameter_bounds` (4 cas) et `tests_parameter_bounds_fast_math` (le même source en `-ffast-math`) | `onto_parameter_bounds` : tel quel sous `knot_eps`, sur la borne la plus proche dans la bande, refus au-delà, pour des bornes inversées ; ±inf refusés et NaN évalué comme avant, dans la cible normale seulement ; points comparés à 10⁻⁹ près ; `value` et dérivées de `BSCurve`, `BSCurveRational`, `CurveTrimmed`, `BSSurface` ; `isoU`, `isoV` ; loft à paramètre imposé ; `make_edge` (deux formes) ; le message de l'exception | sentinelle NaN de 5a7cf7a : la cible fast-math échoue (4 cas sur 4), l'autre passe ; tolérance absolue d'`isoU`, du loft, de `make_edge`, ancien message : échecs |
| `test_brep_json.py::test_old_file_plane_box_grown` | le scénario d'usage en Python : un fichier aux boîtes réduites dans le JSON, relu, coupé juste | sans la croissance : le refus du booléen |
| `test_brep_ops.py::test_chamfer_past_the_axis` | refus, raison, limite ; 0,999 × limite construit | sans le contrôle : « DID NOT RAISE » |

Chaque échec sans correctif a été constaté (correctif neutralisé, test recompilé
et lancé, correctif rétabli).

Comptes en local (Release, env `dev-3.13`, macOS arm64), après l'ajout du 30 nov.
2026, après la relecture de 5a7cf7a : ctest **1074/1074** (dont les dix-sept cas
nouveaux) ; pytest **198 passed** (dont les deux nouveaux). La même suite avec une sonde dans `check` (retirée avant le
commit) qui signale toute face hors de sa boîte : seules les deux faces voulues du
test `legacy_plane_box_grown_when_read` côté ctest, aucune côté pytest.

## 7. Invariants

- Garanti : un booléen, une section ou une découpe ne commence pas sur un
  opérande dont une face a une pcourbe qui sort de la boîte de sa surface en un
  de ses échantillons : 33 points par arête et, pour une B-spline, ses nœuds et
  4 points par intervalle. Une pcourbe de degré 1 est donc toujours vue (ses
  extrêmes sont à ses nœuds) ; une B-spline non rationnelle aux pôles dans la
  boîte n'est jamais signalée à tort.
- Non garanti : une sortie plus étroite que l'écart entre deux échantillons, à
  l'intérieur d'un intervalle de nœuds d'une B-spline de degré 2 ou plus, ou entre
  deux des 33 points d'une autre pcourbe, peut échapper (cas construits à la main
  seulement ; la relecture JSON et `make_face` échantillonnent de même).
- Garanti : un chanfrein dont le contact replie au-delà du centre de courbure de
  l'arête (à une station de l'arête) n'est pas construit.
- Non garanti : `check` ne signale pas la face hors de sa boîte (§ 9, point 2).
- Non garanti : le pli d'un contact sur le prolongement d'une arête ouverte,
  au-delà de ses sommets (stations hors de [u1, u2] non contrôlées : le
  prolongement est découpé ensuite).

## 9. Points validés

Validés le 30 nov. 2026, selon les recommandations :

1. **Le booléen refuse plutôt que de réparer la face** ; la réparation se fait à
   la lecture (`read_brep`), seul chemin par lequel ces faces arrivent.
2. **Un `Issue` dédié dans `check`** pour une face hors de la boîte de sa
   surface : oui, dans une PR à part, avant la v1.0.
3. **Le seuil relatif r ≤ 10⁻⁶ du chanfrein**, indépendant de l'échelle.
4. **La limite d'un chanfrein à un angle donnée sur d1**, la seule distance que
   l'appelant donne, même quand le pli est sur l'autre face.

## 9 bis. Points à valider (ajout du 30 nov. 2026)

5. **La tolérance relative de l'évaluation des B-splines** (§ 3 bis) : un
   paramètre au-delà des bornes de plus de `knot_eps` mais d'au plus `knot_eps`
   fois leur grandeur est ramené sur la borne au lieu de lever. C'est un
   changement du cœur de gbs (`bscurve.h`, `bssurf.h`, `curvetrimmed.h`, et
   `isoU`, `isoV`, loft, `make_edge`, `check` alignés), sans effet sur ce qui
   s'évaluait déjà (mesuré, bit pour bit sous `knot_eps`).
   - La bande : 50 à 100 ulp de la grandeur des bornes, la mesure de l'arrondi de
     a + (b − a)·k / n. Sur un intervalle court loin de zéro ([10⁶ ; 10⁶ + 10⁻⁶]),
     elle vaut 2,2 % de l'intervalle, mais un ulp y vaut 1,2·10⁻¹⁰ et l'intervalle
     n'a que 8 600 valeurs représentables : aucun calcul n'y est plus précis que la
     bande. La borner par l'espacement des nœuds demanderait une recherche
     d'intervalle dans le chemin chaud ; non retenu. En `float`, même rapport
     relatif (bande de 0,012 sur [0, 1000]).
   - La forme : un `std::optional` plutôt qu'un NaN sentinelle, pour qu'une
     compilation en `-ffast-math` (un consommateur des en-têtes) ne plie pas le
     refus.
   *Recommandé* : oui. Oui / non ?
6. **Une exception d'évaluation de gbs qui traverse un booléen ou une section**
   (`OutOfBoundsEval` et ses dérivées, qui ne dérivent pas de `BRepError`) :
   aujourd'hui, comme toute exception qui n'est pas `BRepError`, elle repasse
   après retour arrière (sémantique documentée depuis la PR 267). La faire
   devenir un refus `NonGeneric` (modèle inchangé) distinguerait une exception de
   la géométrie de gbs d'une exception étrangère (rappel, allocation), qui
   continuerait de passer. *Recommandé* : oui, dans une PR à part (elle touche la
   sémantique de toutes les opérations, et cette PR supprime déjà la cause connue
   à l'échelle 1000 ; aucun cas connu ne le déclenche plus, hormis la rainure du
   § 3 bis.3, qui est déjà un refus). Non fait ici. Oui / non ?

## 10. Relecture de d4d7aac

Relecture indépendante : aucun défaut bloquant, « à corriger avant le push, texte
surtout ». Chaque constat de code a son test, constaté en échec sans le correctif
(correctif neutralisé, test recompilé et lancé, correctif rétabli).

**I1. `split` refuse aussi, contrairement à ce que disait la note.**
Cause : les deux `split` appellent `section`, qui refuse ; la note (§ 2.4, § 5) et
`News.md` disaient `split` non couvert. Sur master, `split` découpait la dalle à
la boîte trop petite en 8 faces au lieu de 10, sans erreur.
Correctif : textes accordés (§ 2.2, § 2.4, § 5, `News.md`) ; `split` fait le
contrôle lui-même avant la section, pour que le refus porte son nom (« split: … »,
comme le booléen depuis la PR 267 ; local, la section refuserait de même).
Test : `tests_io_brep_json.legacy_plane_box_split` (refus, `split: `, face nommée,
modèle inchangé ; relue, 10 faces, `check` ok). Sans le contrôle propre à `split` :
le message commence par « section: », le test échoue.

**M1. Faux négatif de `beyond_bounds` : une bosse entre deux échantillons.**
Cause : 33 points par co-arête seulement ; `unbounded_box` (64 points par arête)
avait la même limite à la lecture.
Correctif : une B-spline non rationnelle aux pôles dans la boîte est dedans (sans
échantillon) ; sinon les 33 points, plus, pour une B-spline, ses nœuds et 4 points
par intervalle. `unbounded_box` (lecture et `make_face`) échantillonne de même les
nœuds de l'arête B-spline, pour que la relecture répare ce que le refus voit. La
garantie du § 7 dit ce qui est réellement couvert.
Test : `tests_io_brep_json.beyond_bounds_narrow_bump` (le cas de la sonde p10 : la
face vue hors de sa boîte, la section refusée ; relue, la boîte couvre la bosse et
la section trouve les mêmes arêtes que sur la face à boîte large). Sans
l'échantillonnage des nœuds dans `beyond_bounds` : la face n'est pas vue ; sans
celui d'`unbounded_box` : elle reste hors de sa boîte après relecture.
Suite complète refaite avec ce correctif et la sonde de `check` : voir le § 6.
Le poteau de rayon 0,02 de la sonde ne coupe pas la face même quand sa boîte la
couvre (0 arête dans les deux cas) : le test prend un poteau de rayon 0,1 ; ce
point est signalé à part, hors de cette PR.

**M2. Les nombres de triangles du cône d'avant la PR 266 ne se reproduisent pas.**
Cause : ils dépendaient de la construction (ordre des sommets du profil, sens de
son plan : 1 156 à 1 514 aux options par défaut, 310 à 2 568 à une flèche de
10⁻²).
Correctif : `News.md` et § 4 ne donnent que les nombres nouveaux (208 et 84,
reproduits dans les quatre constructions) et disent que le compte d'avant était
nettement plus grand et dépendait de la construction. Texte seul.

**M3. Une face de bornes naturelles grandie avec la marge de 10 %.**
Cause : la marge est la règle de `make_face` (`unbounded_box` : un dixième de
l'étendue du contour de chaque côté, comme le lecteur STEP), mais une face de
bornes naturelles est sa surface entière : sa boîte grandie (le côté d'un poteau
[0, 2] relu avec [−0,2 ; 2,2]) devenait celle de la face pour `bounding_box` et
la classification.
Correctif : la marge gardée (la règle de `make_face`, dite dans la note et le
commentaire de `grow_boxes`), la face grandie n'est plus de bornes naturelles :
ses fils la bornent.
Test : `tests_io_brep_json.legacy_natural_face_grown` (boîte [−0,2 ; 2,2], face
plus naturelle, boîte englobante du poteau dans [0, 2], `check` ok, texte stable
en écrire, relire, écrire). Sans le correctif : la face reste naturelle.

**M4. Le conseil « read_brep » quand la relecture ne répare pas.**
Cause : un seul message pour toutes les faces hors de leur boîte.
Correctif : `refuse_beyond_bounds` essaie la croissance de la lecture
(`detail::grown_surface`, partagée avec le lecteur) : si elle répare la face, le
conseil `read_brep` ; sinon « build the face again with make_face, on a surface
whose box covers it ». Le message dit ce qui est faux : « the box of the surface
of a face does not cover its boundary ».
Tests : `beyond_bounds_advice` (dalle : conseil `read_brep` ; cylindre dont la
boîte ne couvre qu'un demi-tour : pas de `read_brep`, l'autre conseil, et la
relecture donne le même refus mot pour mot) ; `legacy_plane_box_grown_when_read`
garde le conseil `read_brep`. Sans le correctif (conseil `read_brep` toujours) :
`beyond_bounds_advice` échoue.

**M5. `thick.h` lisait un refus de la section comme « pas d'intersection ».**
Cause : `const bool meet = r && (…)`.
Correctif : un refus de la section fait refuser `offset_solid` / `make_thick`
(« the self-intersection of the offset cannot be checked: » suivi du message de la
section), au lieu de sauter le contrôle.
Test : aucun pour ce chemin. Le cas n'a pas pu être construit : sur un solide qui
a une face hors de sa boîte, `offset_solid` et `make_thick` refusaient bien avant
ce contrôle (« no branch of the intersection of the offsets… », 24 cas essayés par
la relecture, identiques sur master), et l'API ne produit pas une face décalée
hors de sa boîte (les faces décalées sont ajoutées directement, leur boîte tirée
de `face_uv_box` étendue). Ils refusent maintenant à l'entrée (relecture de
87401b0, m1). La suite complète passe avec le changement.
Autres appelants de `section` ou du booléen (recherche) : `boolean.h` propage ;
`thick.h` (`cut` de `make_thick`) propage ; `blend.h` et `face_blend.h` (poche
avalée) lisent un refus comme « pas avalé », le côté prudent, gardé ; les liaisons
Python propagent.

**M6. La boîte d'un cône qui dépasse son sommet est gardée à la relecture.**
Règle de `make_face` antérieure à cette PR ; non traité, cité au § 2.4.

Remarques sans correction demandée : le refus explicite du booléen double celui de
sa section interne (gardé : il nomme `boolean` et refuse avant la copie) ;
`std::span` plutôt que `std::initializer_list` dans `refuse_beyond_bounds` : pas
de gain, gardé.

## 10 bis. Relecture de 87401b0

« Bonne pour le push », quatre mineurs, traités. Chaque correctif de code a son
test, constaté en échec sans lui.

**m1. La raison de l'absence de test du M5 était inexacte.**
Cause : les faces décalées ne passent pas par `make_face` (`thick.h` les ajoute
directement) ; la vraie raison est que `offset_solid` et `make_thick` refusaient
plus tôt, avec un message qui ne disait pas la cause.
Correctif : texte du § 10 (M5) corrigé ; `offset_solid` et `make_thick` appellent
`refuse_beyond_bounds` à l'entrée (« offset_solid: … », « make_thick: … », la face
nommée, le conseil qui s'applique).
Test : `tests_io_brep_json.legacy_plane_box_offset_and_thick` (les deux refusés
exactement, `EdgeOffSurface`, face nommée, modèle inchangé ; relue, la dalle est
décalée à 2,1 × 1,1 × 1,1 et évidée à 2 − 1,9 × 0,9 × 0,9, à 10⁻⁹). Sans le
contrôle d'entrée : le code de l'erreur n'est pas `EdgeOffSurface` (l'ancien refus).

**m2. Le conseil « build the face again with make_face » ne se suit pas pour une
face de solide.**
Cause : rien ne remplace la face d'un solide seule (`make_wire` sur ses arêtes
refuse la couture donnée deux fois).
Correctif : « build the shape again, the face on a surface whose box covers its
boundary (make_face does not grow a closed direction, a sphere, a torus or a
B-spline) », et « … or build the shape again (the face with make_face, which grows
it) » quand la relecture répare.
Test : `beyond_bounds_advice` accordé ; le nouveau texte y est vérifié.

**m3. `unbounded_box` linéaire en nombre de nœuds même quand la boîte ne grandit
pas.**
Correctif : sur un plan ou un cylindre (où le paramètre des directions ouvertes
est une fonction affine du point), une arête B-spline non rationnelle dont les
pôles projetés sont dans la boîte y est tout entière (enveloppe convexe) : ses
nœuds ne sont pas échantillonnés. Le cône (paramètre v non affine pour un point
hors du cône) et les rationnelles gardent l'échantillonnage.
Mesure (sonde de la relecture, face plane bornée par une B-spline de degré 3 à
10 000 intervalles) : boîte qui ne grandit pas, 2,45 ms → 0,12 ms par `make_face` ;
boîte qui grandit, inchangé (2,6 à 2,7 ms : les nœuds servent alors). 1 000
intervalles : 0,33 → 0,04 ms. Suites complètes vertes, mêmes comptes.

**m4. `News.md` : « pcurve … by make_face ».**
Correctif : `make_face` échantillonne les arêtes 3D ; les pcourbes sont
échantillonnées par le contrôle des opérations et par la relecture. Texte seul.

Non traités, comme demandé : D1 à D3 de la relecture (antérieurs, identiques sur
master), reportés dans le rapport.

## 10 ter. Relecture de 5a7cf7a

« À corriger avant le push. » Chaque correctif de code a son test, constaté en
échec sans lui.

**I1. La sentinelle NaN disparaissait sous `-ffast-math`.**
Cause : `onto_parameter_bounds` rendait un NaN pour « refusé », et l'appelant
testait `w != w` : sous `-ffast-math`, le compilateur suppose qu'il n'y a pas de
NaN et plie ce test ; tout paramètre était évalué, la moitié sur la mauvaise borne
(sonde de la relecture : 6 millions sur 12).
Correctif : la fonction rend un `std::optional<T>` ; le test d'appartenance
s'écrit par négation (`!(u < a − eps) && !(u > b + eps)`), qui laisse passer un u
NaN comme avant sans tester de NaN ; l'appelant lève quand l'optionnel est vide.
Test : `tests_parameter_bounds`, compilé deux fois (cible
`tests_parameter_bounds_fast_math`, `-ffast-math`, `/fp:fast` sous MSVC) : hors
bande → levée ; dans la bande → borne la plus proche ; bornes inversées → refus ;
±inf → levée dans la cible normale seulement (§ 10 quater). Avec la sentinelle NaN
remise dans la nouvelle signature, la cible fast-math échoue (4 cas sur 4) et
l'autre passe. `/fp:fast` de MSVC : vérifié par la CI de la PR 269 (§ 10
quater).
Coût : banc de la relecture (appel virtuel, médianes), trois passes entrelacées
avec 5a7cf7a et 14458de : `BSCurve::value` 26,9 à 28,8 ns contre 28,1 à 28,9 et
27,8 à 28,8 ; `BSSurface::derivatives(1,1)` 102 à 119 ns contre 122 à 124 et 113
à 119 : dans le bruit (machine chargée, charge 7 à 11).

**I2. La rainure de clavette n'est pas refusée qu'à l'échelle 1000.**
Correctif : texte (§ 3 bis.3, commentaire du test) : refusée à 800, 1000, 1010,
1500 et 5000, construite à 21 autres échelles de 1 à 100 000, non monotone en
tolérance, antérieure ; rangée dans les limites connues, non corrigée.

**M1. « Volumes identiques aux 17 chiffres » inexact.**
Correctif : texte (§ 3 bis.2) : 47 identiques, un à 2,6·10⁻¹⁶ relatif.

**M2. Des sites gardaient la tolérance absolue pour un paramètre que `value`
accepte.**
Correctif : `isoU`, `isoV`, les paramètres imposés du loft, `make_edge` (deux
formes, les bornes ramenées sur celles de la courbe) et le contrôle
`PCurveRangeMismatch` de `check` passent par `onto_parameter_bounds`. Ce qui reste
à `knot_eps` (comparaisons de nœuds, `to_nurbs`, `brep_json`) est dit au § 3 bis.2
avec la raison.
Test : `tests_parameter_bounds.curves_and_surfaces` (`isoU`, `isoV` à 1000 + 3
ulp et à −1,1·10⁻¹³) et `loft_and_edges` (loft, `make_edge`). Sans le correctif :
`isoU` lève, le loft refuse, `make_edge` refuse (`InvalidBounds`). `check` : sans
test propre (une arête aux bornes au-delà de sa pcourbe ne se construit plus par
`make_edge`).

**M3. Message de l'exception illisible** (« 1000.000000 out of bounds
[0.000000, 1000.000000] »).
Correctif : `std::format("{}")`, la forme exacte la plus courte. Aucun test ni
message ailleurs ne dépendait de l'ancien texte (recherche dans les tests C++ et
Python).
Test : `tests_parameter_bounds.message`.

**M4. `News.md`** : en C++ comme en Python, `value` et `derivatives` ne lèvent
plus pour un dépassement de quelques ulp ; la bande exacte est dite.

**M5.** Rien à changer ; l'argument de la bande et le choix de la forme sont au
§ 9 bis, point 5.

**M6. Marge du test de la pointe** : 10⁻⁶ ramené à 10⁻⁸ (écart mesuré 8,9·10⁻¹⁰).

## 10 quater. CI de la PR 269 : la cible fast-math sous MSVC

Constat : sous MSVC (`/fp:fast`), `tests_parameter_bounds.onto_parameter_bounds
(fast math)` échouait à l'assertion qui teste un NaN. Cause : le test, pas la
fonction ; la garde `__FAST_MATH__` n'est définie que par clang et GCC, et une
compilation en fast math (`-ffinite-math-only` en fait partie) peut supposer
qu'aucune valeur n'est un NaN ni un infini : les assertions sur ±inf passaient
sous clang par chance, non par construction.
Correctif : la cible fast-math définit `GBS_TEST_FAST_MATH`, qui écarte toute
assertion qui produit ou teste un NaN ou un infini (elles restent dans la cible
normale) ; `ulps` avance vers des cibles finies ; les points sont comparés à 10⁻⁹
près (une même expression peut être contractée différemment à deux endroits)
plutôt qu'à l'égalité exacte.
Ce que la cible fast-math garantit alors : pour des paramètres et des bornes
finis, la fonction et les évaluations de `BSCurve`, `BSCurveRational`,
`CurveTrimmed`, `BSSurface`, `isoU`, `isoV`, le loft et `make_edge` lèvent ou
refusent au-delà de la bande, ramènent sur la bonne borne dans la bande, refusent
des bornes inversées, et le message de l'exception. Ce qu'elle ne garantit pas : le
comportement pour un paramètre NaN ou infini dans une compilation en fast math
(indéfini pour le compilateur ; la cible normale le vérifie).
Vérifié : clang 21 en `-ffast-math` (33 assertions) et normal (40), la sentinelle
NaN remise faisant toujours échouer la cible fast-math (4 cas sur 4). Non vérifié
ici : MSVC `/fp:fast` (pas de compilateur, la CI le dira) et GCC (absent de
l'environnement).
