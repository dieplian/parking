# Stationnement Montréal

Carte des règles de stationnement sur rue, à partir des panneaux publiés par la Ville de Montréal.
Pour l'instant, seulement l'arrondissement Ahuntsic-Cartierville.

- Ouvrir `index.html` dans un navigateur. Aucun serveur ni étape de compilation n'est nécessaire.
- Les données sont lues en direct depuis l'API du portail de données ouvertes
  (jeu « Signalisation (stationnement sur rue) », ressource `7f1d4ae9-1a12-46d7-953e-6b9c18c78680`).
- Le texte de chaque panneau (ex. `\P 9h30-10h30 LUNDI 1 AVRIL AU 1 DEC`) est interprété dans le navigateur.
  La couleur d'un poteau correspond à la règle la plus restrictive en vigueur à la date et l'heure choisies.

Pour ajouter un arrondissement, modifier l'objet `ARRONDISSEMENT` dans `index.html`.

La signalisation sur place a toujours priorité sur cette carte.
