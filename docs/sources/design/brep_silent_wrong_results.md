# Résultats faux sans refus : booléen sur une face hors de sa boîte, chanfrein au-delà de l'axe

| | |
|---|---|
| PR | branche `fix/brep-silent-wrong-results` (sur master 1f75993) |
| Origine | relecture de la PR 263 (issue #260), constat « important » ; rapport d'usage de la documentation sur master 1f75993 (défauts 1, 4, 7, 8, 9) |
| Fichiers | `gbs-brep/closure.h` (`detail::beyond_bounds`), `gbs-brep/section.h` (`section_detail::refuse_beyond_bounds`, les deux `section`), `gbs-brep/boolean.h`, `gbs-io/brep_json.h` (`Reader::grow_boxes`, en-tête), `gbs-brep/fillet.h` (`contact_pcurve`, `chamfer_law`), `gbs-brep/model.h` et `gbs-brep/full_round.h` (commentaires d'en-tête), `tests/tests_io_brep_json.cpp`, `tests/tests_brep_fillet.cpp`, `python/tests/test_brep_json.py`, `python/tests/test_brep_ops.py`, `News.md`, `docs/sources/design/brep8_pr05_full_round_seam.md` (statut validé), cette note |
| Statut | À valider (§ 9) |

## 1. Objectif

Deux opérations donnaient un résultat faux sans rien dire, `check` passant sur le
résultat. Elles refusent maintenant (ou donnent le bon résultat), avec un message
qui dit quoi faire. Aucune API ne change : seulement des refus à la place de
résultats faux, et des commentaires d'en-tête accordés au comportement.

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
   boîte que lui donnerait `make_face` (le même `detail::unbounded_box`). Les
   autres faces, et toutes celles des fichiers écrits depuis la PR 263, restent
   telles qu'écrites : la relecture d'un fichier récent reste `brep::equal` au
   modèle écrit (testé). Une face aux identifiants morts, ou dont la géométrie ne
   s'évalue pas, est laissée telle quelle (`check` le dira), la lecture ne lève
   toujours pas d'exception.
2. **Au booléen et à la section** : avant tout travail, `fuse`, `cut`, `common` et
   les deux `section` refusent un opérande qui a une telle face :
   `BuildErrc::EdgeOffSurface`, la face nommée, le message « the boundary of a
   face runs beyond the bounds of its surface (…): read the model again with
   read_brep, or build the face again with make_face ». Le conseil a été vérifié :
   le même modèle relu par le lecteur corrigé est coupé juste (C++ et Python).

`detail::beyond_bounds(m, f)` échantillonne les pcourbes (33 points par co-arête,
dans le domaine de la pcourbe) et dit vrai dès qu'un point sort de la boîte de la
surface de plus de 10⁻⁵ de son étendue, la bande que `value_onto_bounds` ramène
déjà sur le bord pour `check`. Coût : 33 évaluations de pcourbe par co-arête
des opérandes, négligeable devant l'opération.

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
(ctest 1059 cas), en dehors du nouveau test. Aucun cas existant ne change de
résultat.

### 2.4 Ce qui n'est pas couvert

- `check` ne signale pas une telle face (pas de nouvel `Issue` : ce serait une
  addition à l'énumération publique) ; voir § 9, point 2.
- Les autres opérations qui travaillent dans `face_uv_box` (`split`, `thick`,
  `offset_solid`, les congés entre faces) ne refusent pas une telle face ; elles
  ne la rencontrent que sur un modèle construit à la main, la lecture JSON la
  corrigeant désormais. Le lecteur STEP passe par `make_face_use` et n'est pas
  concerné ; le lecteur IGES n'ajoute pas de faces BREP.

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
- `News.md` : le maillage du cône de révolution qui change avec la PR 266, mesuré
  sur un module d'avant la PR 266 et sur cette branche (rayon 1, hauteur 2) :
  2 924 → 208 triangles aux options par défaut, 932 → 84 à une flèche de 10⁻².
  (Le rapport d'usage citait 2 568 ; non retrouvé, les valeurs mesurées sont
  écrites.)

Non traités, décisions de l'auteur en attente : défauts 2, 3, 5 (au-delà du
commentaire), 6 du rapport.

## 5. Ce qui change pour un appelant

| opération | avant | maintenant |
|---|---|---|
| `read_brep` d'un fichier écrit avant la PR 263, face plane, cylindrique ou conique hors de sa boîte | relue telle quelle | boîte grandie (copie de la surface) ; seul cas où la relecture n'est pas `brep::equal` à l'écrit |
| `fuse` / `cut` / `common`, `section`, sur un tel modèle construit à la main | résultat faux possible | refus `EdgeOffSurface`, face nommée |
| `chamfer`, `chamfer_angle`, `chamfer_geometry`, distance ≥ rayon de courbure de l'arête dans une face | construit, faux | refus `TooLarge`, avec `limit` |

## 6. Tests

| test | ce qu'il vérifie | échoue sans le correctif |
|---|---|---|
| `tests_io_brep_json.legacy_plane_box_grown_when_read` (25 assertions) | dalle aux plans de boîte [0, 1]² : deux faces repérées, `check` ok ; `cut` et `section` refusés, `EdgeOffSurface`, la face nommée, le conseil `read_brep`, le modèle inchangé ; relue : boîtes grandies (au moins [0, 2] en u), `check` ok, volume 2 − 0,04π à 10⁻⁶ ; un modèle récent relu `brep::equal` | sans la croissance à la lecture : `beyond_bounds` vrai après relecture ; sans le refus : `cut` « réussi » |
| `tests_brep_fillet.chamfer_past_the_axis` (90 assertions) | d = 0,5, 0,51, 0,7, 1,0 refusés, `TooLarge`, limite 0,5, arête et disque nommés, modèle inchangé ; 0,49 et 0,999 × 0,5 construits, volume exact ; deux distances (disque : refusé ; d1 sur le cylindre : construit) ; une face par arête ; `chamfer_angle` depuis le cylindre (limite 0,5 / tan 60°) et depuis le disque ; `chamfer_geometry` ; `equal` faux puis vrai après `compact` | sans le contrôle : 0,5 construit |
| `test_brep_json.py::test_old_file_plane_box_grown` | le scénario d'usage en Python : un fichier aux boîtes réduites dans le JSON, relu, coupé juste | sans la croissance : le refus du booléen |
| `test_brep_ops.py::test_chamfer_past_the_axis` | refus, raison, limite ; 0,999 × limite construit | sans le contrôle : « DID NOT RAISE » |

Chaque échec sans correctif a été constaté (correctif neutralisé, test recompilé
et lancé, correctif rétabli).

Comptes en local (Release, env `dev-3.13`, macOS arm64) : ctest **1059/1059**
(dont les deux cas nouveaux) ; pytest **198 passed** (dont les deux nouveaux).

## 7. Invariants

- Garanti : un booléen ou une section ne commence pas sur un opérande dont une
  face a un contour hors de la boîte de sa surface.
- Garanti : un chanfrein dont le contact replie au-delà du centre de courbure de
  l'arête (à une station de l'arête) n'est pas construit.
- Non garanti : `check` ne signale pas la face hors de sa boîte (§ 9, point 2).
- Non garanti : le pli d'un contact sur le prolongement d'une arête ouverte,
  au-delà de ses sommets (stations hors de [u1, u2] non contrôlées : le
  prolongement est découpé ensuite).

## 9. Points à valider

1. **Refuser en amont plutôt que réparer la face dans le booléen** : le booléen
   pourrait grandir lui-même la boîte des copies (plan, cylindre, cône). Le refus
   laisse la réparation à la lecture, seul chemin par lequel ces faces arrivent,
   et ne modifie rien en silence. *Recommandé* : le refus. Oui / non ?
2. **Un `Issue::PCurveBeyondBounds` dans `check`** (une valeur ajoutée à
   l'énumération publique, liée en Python) pour qu'une telle face ne passe plus
   `check` : une PR à part. *Recommandé* : oui, à part, avant la v1.0.
3. **Le seuil r ≤ 10⁻⁶ du chanfrein**, plutôt qu'une longueur de contact
   rapportée à la tolérance. *Recommandé* : le seuil relatif, indépendant de
   l'échelle. Oui / non ?
4. **La limite d'un chanfrein à un angle donnée sur d1**, même quand le pli est
   sur l'autre face. *Recommandé* : d1 est la seule distance que l'appelant donne.
   Oui / non ?
