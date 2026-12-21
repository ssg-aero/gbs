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

| # | Refus | Gardé (`StepIssue::kept`) |
|---|---|---|
| R1 | `edge_curve` : un sommet à plus de `max_tolerance` de la courbe, ou des sommets contraires à son sens | une arête libre, à la tolérance qu'il lui faut (1,001 fois l'écart mesuré, comme pour les autres arêtes) |
| R1 | `edge_curve` : courbe non lue | rien, le rapport seul |
| R2 | face dont une arête n'est pas lue | ses autres arêtes en wire ouvert, sa surface |
| R3 | seam impossible, surface décalée qui se replie | ses arêtes, sa surface si elle se construit |
| R4 | boucle non ordonnable | un wire par chaîne d'arêtes, dans l'ordre du fichier, sa surface |
| R5 | refus du constructeur (`EdgeOffSurface`, `CrossesSeam`, `HoleOutsideOuter`…) | ses boucles entières, sa surface |
| R6 | surface ou type de face non pris en charge | ses arêtes ; sa surface si elle se lit |
| R7, R8 | solide sans toutes ses faces, ou refusé par `make_solid` | le shell rendu à sa place, **avec ou sans l'option** (il est déjà dans `root`) ; avec l'option, les shells de ses vides, à part |

Ne sont pas concernés : le BREP à facettes, les nœuds d'assemblage en erreur
(rapport seul) et la lecture IGES.

## 3. API

Uniquement des membres ajoutés en fin d'agrégat, avec une valeur par défaut :

```cpp
struct StepReadOptions { /* … */ bool keep_refused{false}; };
struct StepIssue       { /* id, type, message */
    std::vector<brep::ShapeId> kept;                      // ce que le modèle garde de l'entité
    brep::BuildErrc code;                                 // la cause, en code
    double deviation;                                     // l'écart en cause, NaN si non mesuré
    std::vector<std::shared_ptr<Surface<double, 3>>> surfaces; };
struct StepReadResult  { /* root, report */ std::optional<brep::ShapeId> refused; };
```

- `refused` est un compound de tout ce qui est gardé à part, absent si rien ne
  l'est. `report.check` ne porte que sur `root`.
- **Marquage** : par le rapport et par ce compound. Aucun attribut nouveau dans
  `Model`. Un wire porte l'identifiant externe (`#id`) et le nom de sa face.
- `code` et `deviation` sont remplis même sans l'option pour une arête trop loin
  de ses sommets (l'écart est déjà mesuré). Pour une face, `deviation` (causes
  `EdgeOffSurface` et `PCurveApproximation`) est mesurée avec l'option seulement :
  le plus grand écart des points échantillonnés des arêtes à la surface.
- En mode `strict`, l'option est sans effet : le premier refus est une erreur.
- **Python** : `read_step(..., keep_refused=False)`. Le résultat reste la paire
  `(root, report)` : c'est un tuple nommé `StepReadResult`, qui a en plus
  l'attribut `refused` (`None` si rien n'est gardé). Le code existant, qui le
  déballe en deux, ne change pas.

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
   sans couture. En contrepartie, effacer les arêtes de `refused` abîmerait
   `root` ; on efface le compound et ses wires, pas ses arêtes.
5. **Assemblages.** Chaque instance garde le `ShapeCopier` qui l'a placée. Les
   entités gardées passent par le même copieur : elles sont à la place de
   l'instance, sur ses arêtes. `kept` et `surfaces` ont alors une entrée par
   place.
6. **Aucune entité orpheline.** Avec l'option, toute entité créée par la lecture
   que ni `root` ni `refused` ne contient est effacée.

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
  `keep_refused_unsupported` (R6), `keep_refused_solids` (R7, R8),
  `keep_refused_in_an_assembly` (une pièce à deux places).
- Chaque cas est lu sans puis avec l'option. On compare `root` (identifiants,
  paramètres, sommets, tolérances) et le rapport. On vérifie qu'il ne reste
  aucun orphelin avec l'option, qu'aucun wire gardé n'est dans `root`, que
  `check` accepte `refused`, et que `strict` laisse le modèle vide.
- `keep_refused_faces` répare aussi la boîte : une face sur le wire gardé, le
  shell refermé, un solide de volume 24.
- `without_keep_refused` : fichiers lus en entier, et nombre d'entités d'une
  lecture partielle sans l'option fixé à celui d'avant.

## 7. Points à valider

1. `StepIssue::surfaces` (§ 3.1) : la surface par le rapport, hors du modèle.
2. Les arêtes de `refused` partagées avec `root` (§ 4, point 4), plutôt que des
   copies.
3. Les orphelins laissés sans l'option (§ 4) : les effacer serait un changement
   du modèle lu, à décider à part.

## 8. Limites

- Une entité refusée partagée par deux éléments racines du fichier est gardée à
  la place du premier seulement.
- Si l'élément racine lui-même ne se lit pas, sa place dans l'assemblage n'est
  pas connue : ce qui est gardé reste dans les coordonnées de sa représentation.
- La boîte d'une surface dont une arête manque peut être plus petite que la face.
