# Lecture STEP : garder les entités refusées

| | |
|---|---|
| Branche | `feat/step-read-keep-refused` |
| Documents de référence | [step_reader.md](step_reader.md) (question 8, lecture partielle), [step_pr06_topology.md](step_pr06_topology.md) (§ 3.5, retour arrière), [step_pr09_assemblies.md](step_pr09_assemblies.md) (instances) |
| Fichiers | `gbs-io/step/reader.h`, `gbs-brep/edit.h` (`ShapeCopier::moved`), `python/gbsBindBrep.cpp`, `tests/tests_step_read.cpp`, `python/tests/test_step.py`, guide « Data exchange », `News.md`, cette note |
| Statut | À valider (§ 7) |

## 1. Objectif

La lecture est partielle : une face impossible à construire est laissée de
côté, son shell reste ouvert et il est rendu à la place du solide. Le rapport
dit ce qui manque, mais le modèle n'en garde rien. Une interface d'import ne
peut donc ni le montrer, ni aider à le réparer.

L'option `StepReadOptions::keep_refused` garde la géométrie de ce qui est
refusé. Elle est **fausse par défaut**. Avec ou sans elle, la forme lue
(`root`) est la même, avec les mêmes identifiants. Rien de gardé n'entre dans
`root`.

![Le shell lu, en gris ; à part, les arêtes de la face refusée en rouge et sa surface, translucide, 0,5 au-dessus](../brep/images/dx_refused.png)

*Une boîte dont la face du dessus repose sur un plan placé 0,5 au-dessus de
ses arêtes, lue avec `keep_refused`.*

## 2. Ce qui est gardé

On garde la **géométrie seule**. Aucune face n'est faite d'une face refusée :
elle annoncerait une région qu'on ne connaît pas, ou une tolérance que les
booléens, les congés et le maillage prendraient au mot.

| # | Refus | Gardé (`StepIssueDetail::kept`) |
|---|---|---|
| R1 | `edge_curve` : un sommet à plus de `max_tolerance` de la courbe, ou des sommets contraires à son sens | une arête libre, à la tolérance qu'il lui faut (1,001 fois l'écart mesuré, comme pour les autres arêtes) |
| R1 | `edge_curve` : courbe non lue | rien, le rapport seul |
| R2 | face dont une arête n'est pas lue | ses autres arêtes en wire ouvert, sa surface |
| R3 | seam impossible, surface décalée qui se replie | ses arêtes, sa surface si elle se construit ; une surface décalée est bornée par la boîte des arêtes et peut s'y replier |
| R4 | boucle non ordonnable | un wire par chaîne d'arêtes, dans l'ordre du fichier, sa surface |
| R5 | refus du constructeur (`EdgeOffSurface`, `CrossesSeam`, `HoleOutsideOuter`…) | ses boucles entières, sa surface |
| R6 | surface ou type de face non pris en charge | ses arêtes ; sa surface si elle se lit et si ses arêtes lui donnent une boîte (aucune sur une surface sans bornes dont toutes les arêtes sont refusées, comme une bande de cylindre) |
| R7, R8 | solide sans toutes ses faces, ou refusé par `make_solid` | le shell rendu à sa place, **avec ou sans l'option** (il est déjà dans `root`) ; avec l'option, les shells de ses vides, avec leurs faces, à part, sauf si `root` contient le shell ou l'une de ses faces (fichier malformé : le vide est la coque extérieure, ou en reprend des faces) |

Ne sont pas concernés : le BREP à facettes, les nœuds d'assemblage en erreur
(rapport seul) et la lecture IGES.

## 3. API

Uniquement des membres ajoutés en fin d'agrégat, avec une valeur par défaut. `StepIssue` et
`StepReadResult` gardent leurs membres : un code qui les décompose (`auto [root, report] = …`,
`auto [id, type, message] = issue`) ou les construit, par position ou par désignation, compile comme
avant (test `api_of_the_previous_release`).

```cpp
struct StepReadOptions { /* … */ bool keep_refused{false}; };
struct StepIssue       { /* id, type, message : inchangé */ };
struct StepIssueDetail {                                  // nouveau
    std::vector<brep::ShapeId> kept;                      // ce que le modèle garde de l'entité
    brep::BuildErrc code;                                 // la cause, en code
    double deviation;                                     // l'écart en cause, NaN si non mesuré
    std::vector<std::shared_ptr<Surface<double, 3>>> surfaces; };
struct StepReadReport  { /* … */
    std::vector<StepIssueDetail> unsupported_details;     // un par entrée de unsupported, même ordre
    std::vector<StepIssueDetail> failed_details;          // un par entrée de failed, même ordre
    std::optional<brep::ShapeId> refused; };
```

**Pourquoi des vecteurs à part.** Tout membre ajouté à `StepIssue`, même un seul qui regrouperait
les quatre, casse sa décomposition structurée (3 noms pour 4 membres). Le seul moyen de n'en rien
casser est de laisser `StepIssue` à trois membres et de mettre le reste à côté, au même indice. Ce
que ça change : l'appelant lit `report.failed_details[i]` au lieu de `report.failed[i].kept`.
`StepReadReport` n'est décomposé par personne (16 membres avant cette PR) : on y ajoute en fin.
Une piste écartée : simuler une paire pour `StepReadResult` par `std::tuple_size` et `get`.

- `refused` est un compound de tout ce qui est gardé à part, absent si rien ne
  l'est. `report.check` ne porte que sur `root`.
- **Marquage** : par le rapport et par ce compound. Aucun attribut nouveau dans
  `Model`. Un wire porte l'identifiant externe (`#id`) et le nom de sa face.
- `code` et `deviation` sont remplis même sans l'option pour une arête trop loin
  de ses sommets (l'écart est déjà mesuré). Pour une face, `deviation` (causes
  `EdgeOffSurface` et `PCurveApproximation`) est mesurée avec l'option seulement :
  le plus grand écart des points échantillonnés des arêtes à la surface, là où
  ils ont des paramètres sur elle. Une arête qui sort des bornes de la surface
  laisse `deviation` à NaN : ses points hors bornes n'ont pas de paramètres.
- En mode `strict`, l'option est sans effet, modèle compris : le premier refus
  est une erreur, et aucune entité orpheline n'est effacée.
- **Python** : `read_step(..., keep_refused=False)`. Le résultat reste la paire
  `(root, report)`, comme avant ; les noms suivent le C++ : `report.refused`
  (`None` si rien n'est gardé), `report.failed_details`,
  `report.unsupported_details` (`StepIssueDetail`).

### 3.1 Pourquoi `surfaces`, hors du modèle

`ShapeId` ne désigne aucune surface libre : dans le modèle, une surface
n'existe que par une face. Ranger la surface dans une face à bornes naturelles
la ferait passer pour une face lue, alors que l'étendue vraie n'est pas connue.
La surface est donc donnée par le rapport, bornée par la boîte des arêtes
gardées (celle que le lecteur aurait prise, marge de 10 % comprise). Pour
l'afficher, l'appelant en fait une face dans un modèle à lui
(`make_face(m, surface)`), comme la figure ci-dessus.

## 4. Mise en œuvre

1. **Noter pendant la lecture, garder après.** Un refus est noté (entité, entrée
   du rapport, contexte, élément racine). Les entités gardées sont créées
   quand `root` est fini : les identifiants de `root` ne peuvent donc pas
   dépendre de l'option.
2. **Relire les boucles.** Les arêtes déjà lues sont reprises telles quelles,
   coupes comprises ; les autres sont lues à ce moment, sans entrée nouvelle au
   rapport.
3. **Ne rien changer à `root`.** `make_wire_ordered` fusionne des sommets et
   `make_edge` relève leur tolérance. Les wires gardés sont donc écrits
   directement, un par chaîne d'arêtes partageant leurs sommets, et une arête
   qui demande une tolérance plus grande reçoit ses propres sommets.
4. **Arêtes partagées avec le shell.** Les wires gardés utilisent les arêtes des
   faces voisines, comme le fichier : une face construite dessus ferme le shell
   sans couture. En contrepartie, effacer tout l'arbre de `refused` abîmerait
   `root`. Pour jeter ce qui est gardé, on efface ce que `root` ne contient pas :
   le compound, ses wires, les shells de vides et leurs faces, les arêtes et
   sommets propres aux entités gardées. Le guide et la docstring Python le disent.
5. **Assemblages.** Chaque instance garde le `ShapeCopier` qui l'a placée. Les
   entités gardées passent par le même copieur : elles sont à la place de
   l'instance, sur ses arêtes. `kept` et `surfaces` ont alors une entrée par
   place.
6. **Vides.** Le shell d'un vide n'est gardé à part que si `root` ne le contient
   pas et ne contient aucune de ses faces. Sinon (vide donné comme coque
   extérieure, ou qui en reprend des faces), il est déjà dans `root` et n'est pas
   gardé.
7. **Aucune entité orpheline.** Avec l'option, hors mode strict, toute entité
   créée par la lecture que ni `root` ni `refused` ne contient est effacée.

**Sans l'option**, des entités restent orphelines, comme avant cette PR : les
arêtes et sommets lus pour une face refusée et utilisés par elle seule, et les
shells des vides d'un solide refusé. Les effacer changerait le modèle lu sans
l'option, ce que cette PR s'interdit.

## 5. Tolérances

Aucun seuil nouveau, aucune limite desserrée pour la forme lue. L'arête libre
de R1 dépasse `max_tolerance`, par définition : elle reste hors de `root`.

## 6. Tests

`tests/tests_step_read.cpp`, sur des cas réduits tirés des fichiers de test
(une ligne changée) :

- `keep_refused_edges` (R1, R2), `keep_refused_faces` (R3, R4, R5),
  `keep_refused_offset_that_folds` (R3, surface décalée qui se replie),
  `keep_refused_unsupported` (R6), `keep_refused_in_an_assembly` (une pièce à
  deux places).
- `keep_refused_solids` (R7, R8) : vide gardé à part quand la coque extérieure
  est ouverte ; vide ouvert à ses propres faces, refusé par `make_solid` (le cas
  naturel) ; vides malformés, égaux à la coque extérieure ou à ses faces, qui ne
  sont pas gardés.
- `keep_refused_strict` : la boîte avec un vide écrit en
  `ORIENTED_CLOSED_SHELL(.F.)`, lue en strict avec et sans l'option : même modèle,
  la coque orpheline comprise.
- `api_of_the_previous_release` : décomposition et initialisation, par position et
  par désignation, de `StepReadResult` et de `StepIssue`, comme avant l'option.
- Chaque cas est lu sans puis avec l'option. On compare `root` (identifiants,
  paramètres, sommets, tolérances) et le rapport. On vérifie qu'il ne reste
  aucun orphelin avec l'option, qu'aucun wire, face ni shell gardé n'est dans
  `root`, que `check` accepte `refused`, que le nettoyage du guide laisse `check`
  de `root` inchangé, et que `strict` laisse le modèle vide.
- `keep_refused_faces` répare aussi la boîte : une face sur le wire gardé, le
  shell refermé, un solide de volume 24.
- `without_keep_refused` : fichiers lus en entier, et nombre d'entités d'une
  lecture partielle sans l'option fixé à celui d'avant.

## 7. Points à valider

Les trois points de la première version sont acceptés : la surface par le
rapport (`StepIssueDetail::surfaces`, § 3.1), les arêtes de `refused` partagées
avec `root` (§ 4, point 4), les orphelins laissés sans l'option (§ 4).

1. `StepIssue` laissé à trois membres, le reste dans `failed_details` et
   `unsupported_details` (§ 3).

## 8. Limites

- Une entité refusée partagée par deux éléments racines du fichier est gardée à
  la place du premier seulement.
- Si l'élément racine lui-même ne se lit pas, sa place dans l'assemblage n'est
  pas connue : ce qui est gardé reste dans les coordonnées de sa représentation.
- La boîte d'une surface dont une arête manque peut être plus petite que la face.
