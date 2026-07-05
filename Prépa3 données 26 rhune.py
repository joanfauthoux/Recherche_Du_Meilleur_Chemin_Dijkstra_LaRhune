##########################################################
# Importation des bibliothèques et répertoire par défaut #
##########################################################
import pandas as pd
import numpy as np
import json
import os
from math import sin, cos, acos, pi, floor
import matplotlib.pyplot as plt
import time
from graphics import *

#PARTIE 1-----------------------------------------------------------------------------------

######################################
# Récupération des données du graphe #
######################################
'''
Quatre fichiers tabulaires csv :

    - aretes.csv : les lignes correspondent aux arêtes. Une colonne distance a été ajoutée
      par rapport au fichier original.
    - sommets.csv : les lignes correspondent aux sommets du graphe.
    - matrice_poids.csv: matrice des poids-distances, telle que définie dans le cours pour 
      l'algorithme de Floyd-Warshall (0 dans la diagonale, inf pour les arcs absents)
      Les index et les noms de colonnes correspondent aux identifiants des sommets.
    - matrice_adjacence.csv : matrice d'adjacence. Les lignes et les colonnes correspondent aux identifiants des sommets.

Deux fichiers json, pour une importation directe dans des dictionnaires :

    - dicsucc.json : pour récupérer le dictionnaire des successeurs
    - dicsuccdist.json : pour récupérer les successeurs et les distances
'''

os.chdir(r'D:\Joan\Etudes\BUT\BUT1\Semestre2\S2.02')

############################################################
# Calcul de la  distance entre deux points A et B dont     #
# on connait la lattitude et la longitude                  #
# Cette fonction a été utilisé pour calculer les distances #
############################################################
# https://fr.wikipedia.org/wiki/Distance_du_grand_cercle
'''La distance du grand cercle, également appelée distance orthodromique, 
est la plus courte distance entre deux points sur une sphère. 
La surface de la Terre étant approximativement sphérique, 
la distance du grand cercle est généralement employée pour mesurer 
la distance entre deux points à sa surface, à partir de leur longitude et leur latitude.'''
def distanceGPS(latA,latB,longA,longB):
    # Conversions des latitudes en radians
    ltA=latA/180*pi
    ltB=latB/180*pi
    loA=longA/180*pi
    loB=longB/180*pi
    # Rayon de la terre en mètres (sphère IAG-GRS80)
    RT = 6378137
    # angle en radians entre les 2 points 
    S = acos(round(sin(ltA)*sin(ltB) + cos(ltA)*cos(ltB)*cos(abs(loB-loA)),14))
    # distance entre les 2 points, comptée sur un arc de grand cercle
    return S*RT


################################
#            IMPORT            #
################################

# Importation des csv
df_aretes = pd.read_csv("data/aretes.csv",index_col = 0, sep =';')
df_sommets = pd.read_csv("data/sommets.csv", index_col = 0, sep = ';')

df_matpoids = pd.read_csv("data/matrice_poids.csv", index_col = 0, sep = ';')
df_matpoids.columns = df_matpoids.index

df_matadj = pd.read_csv("data/matrice_adjacence.csv", index_col = 0, sep = ';')
df_matadj.columns = df_matadj.index

#Importation des json (par défaut les clés sont importées sous forme de chaînes de caractères, on corrige)

#############################
# Dictionnaire dicsucc.json #
#############################
with open("data/dicsucc.json", "r") as fichier:
    dicsucc = json.load(fichier)
# Convertir les clés en entiers
dicsucc = {int(k): v for k, v in dicsucc.items()}

#################################
# Dictionnaire dicsuccdist.json #
#################################
with open("data/dicsuccdist.json", "r") as fichier:
    dicsuccdist = json.load(fichier)
# Convertir les clés en entiers
dicsuccdist = {int(k): v for k, v in dicsuccdist.items()}


##############
# Complément #
##############

# transformation dataframe matrice des poids en tableau numpy   
tableau_poids = np.array(df_matpoids)

# transformation matrice des poids en liste de liste
n = len(tableau_poids)
liste_poids = [[tableau_poids[i, j] for j in range(n)] for i in range(n)]

# Correspondance indice <--> identifiant pour chaque sommet
# On peut éventuelleùent définir des fonctions ou des dictionnaires de corresponances
# Exemple : 
# les dictionnaires de correspondance
correspindsom = {}
correspsomind = {}
i = 0
for som in df_sommets.index : 
    correspindsom[i] = som
    correspsomind[som] = i
    i = i+1


print("Avant suppression des sommets ---- ", len(dicsucc))
def parcoursProfondeur(dic, sommetDepart):
    
    sommets = [sommetDepart] 
    parcours = {} #cle : [1, true]
    
    #Préparation du parcours
    for sommet in dic.keys():  
        parcours[sommet] = [None, False]
        

    while len(sommets) > 0:
        sommet = sommets.pop()
        
        #On parcours les successeurs du sommet
        for succ in dic[sommet]:
            
            if(parcours[succ][1] == False):
                sommets.append(succ)
                parcours[succ] = [sommet,True]
                
    return parcours
    
parcours = parcoursProfondeur(dicsucc, 11887639061)

#Création de la liste des sommets non accessibles
sommetNonAccessible = []
for sommet in parcours:
    if(parcours[sommet][1] == False):
        sommetNonAccessible.append(sommet)
        
#Suppression dans le dicsucc
for sommet in sommetNonAccessible:
    dicsucc.pop(sommet)
    
print("Après suppression des sommets ---- ", len(dicsucc))

#Suppression dans le dicsuccdist
for sommet in sommetNonAccessible:
    dicsuccdist.pop(sommet)
    
print("Après suppression des sommets ---- ", len(dicsuccdist))

lst_sommet = []
for sommet in dicsucc.keys():
    lst_sommet.append(sommet)
    
#Suppression dans df_matadj
df_matadj = df_matadj.loc[lst_sommet, lst_sommet]
df_matpoids = df_matpoids.loc[lst_sommet, lst_sommet]
df_sommets = df_sommets.loc[lst_sommet, :]

#On redéfinie les numeros
correspindsom = {}
correspsomind = {}
i = 0
for som in df_sommets.index : 
    correspindsom[i] = som
    correspsomind[som] = i
    i = i+1
    
#Dijkstra

def extractmin(dist, atraiter):
    mini=[None, float('inf')]
    
    for sommet in atraiter:

        if(dist[sommet][0] < mini[1]):
            mini=[sommet, dist[sommet][0]]
    
    atraiter.remove(mini[0])
    return mini[0]

def dijkstra(sommetDepart):

    #-----------Initialisation--------------
    
    dists = {} #sommet : [distance, prédécesseur]
    atraiter = []
    
    for sommet in dicsuccdist:
        atraiter.append(sommet)
        
        dists[sommet] = [float('inf'), None]
        
    dists[sommetDepart] = [0, None]
    
    #-------------------------------------
    print('Traitement...')
    while(len(atraiter) != 0):
        
        s = extractmin(dists, atraiter)
        
        #Récupération des successeurs
        for sommet in dicsuccdist[s]:
            succs = sommet[0]
            poids = sommet[1]
            
            if succs in atraiter:
                nouvelle_dist = dists[s][0] + poids
                if nouvelle_dist < dists[succs][0]:
                    dists[succs] = [nouvelle_dist, s]

    return dists

def reconstitution(pred, dep, arr):
    print("Reconstitution du chemin...")
    s = arr
    chemin = [arr]
    
    while s != dep and s is not None:
        predecesseur = pred[s][1]
        if predecesseur is None:
            break
        chemin.insert(0, predecesseur)
        s = predecesseur
    
    distance = pred[arr][0]
    return chemin, distance

dijkstraS = dijkstra(11887639061)

reconstitution(dijkstraS, 11887639061, 255240960) #Place de Sare

print(min(dijkstra(255240960)[11887639061],  #Place de Sare
          dijkstra(11504233885)[11887639061],#Col de Saint Ignace
          dijkstra(954312037)[11887639061],#Sare (Zaspi Fago)
          dijkstra(705826604)[11887639061],#Olhette (Trabenia)
          dijkstra(13131521005)[11887639061], #Place d'Ascain
          dijkstra(255237930)[11887639061], #Port de lizuniaga
          dijkstra(2284821765)[11887639061], #Vera (Casa Izea)
          dijkstra(6765204693)[11887639061], #Col d'Ibardin
          dijkstra(2060603066)[11887639061]#Col des abeilles
          )
      )

def Astar():
    print("A compléter")

#PARTIE 2-----------------------------------------------------------------------------------

def dijkstra_visuel(sommetDepart, sommetArrivee, win, df_sommets, lat_min, lat_max, lon_min, lon_max):
    #-----------Initialisation--------------
    
    dists = {} #sommet : [distance, prédécesseur]
    atraiter = []
    
    for sommet in dicsuccdist:
        atraiter.append(sommet)
        
        dists[sommet] = [float('inf'), None]
        
    dists[sommetDepart] = [0, None]
    
    #-------------------------------------
    print('Traitement...')
    while(len(atraiter) != 0):
        
        s = extractmin(dists, atraiter)
        
        if s == sommetArrivee:
            break
        
        #Afficher les sommets comme parcourue
        lat = df_sommets.loc[s, "lat"]
        lon = df_sommets.loc[s, "lon"]
        x = (lon - lon_min) / (lon_max - lon_min) * 1167
        y = (lat_max - lat) / (lat_max - lat_min) * 717
        
        c = Circle(Point(x, y), 3)
        c.setFill("red")
        c.draw(win)
        
        #Récupération des successeurs
        for sommet in dicsuccdist[s]:
            succs = sommet[0]
            poids = sommet[1]
            
            if succs in atraiter:
                nouvelle_dist = dists[s][0] + poids
                if nouvelle_dist < dists[succs][0]:
                    dists[succs] = [nouvelle_dist, s]
                    
                    #Tracer la ligne
                    lat2 = df_sommets.loc[succs, "lat"]
                    lon2 = df_sommets.loc[succs, "lon"]
                    x2 = (lon2 - lon_min) / (lon_max - lon_min) * 1167
                    y2 = (lat_max - lat2) / (lat_max - lat_min) * 717
                    
                    ligne = Line(Point(x, y), Point(x2, y2))
                    ligne.setOutline("red")
                    ligne.setWidth(1)
                    ligne.draw(win)
                    
    return dists
                    
                    
def main():
    
    #convertir coordonnée en pixel : x = (valeur − min / max − min ) ​× largeur
    #convertir coordonnée en pixel : x = (max − valeur / max − min ) ​× hauteur

    #Image de fond d'écran 
    win = GraphWin("La Rhune", 1167, 717)
    backgroundImage = Image(Point(583,358), "laRhune.png")
    backgroundImage.draw(win)


    #Borne de la cartes
    """
    lat_min = df_sommets["lat"].min()
    lat_max = df_sommets["lat"].max()
    lon_min = df_sommets["lon"].min()
    lon_max = df_sommets["lon"].max()
    """
    
    lat_max = 43.35002  
    lat_min = 43.27846   
    lon_min = -1.73344
    lon_max = -1.572983

    # Affichage des sommets
    for i in range(len(df_sommets)): 
        
        #Convertir les coordonnées GPS en Pixel
        lat = df_sommets.iloc[i]["lat"]
        lon = df_sommets.iloc[i]["lon"]
        x = (lon - lon_min) / (lon_max - lon_min) * 1167
        y = (lat_max - lat) / (lat_max - lat_min) * 717
        
        #Tracer le point
        c = Circle(Point(x, y), 2)
        c.setFill("red")
        c.draw(win)
    
    # Tracé des arêtes
    for sommet in dicsucc:
        
        #Récup latitude longitude
        lat1 = df_sommets.loc[sommet, "lat"]
        lon1 = df_sommets.loc[sommet, "lon"]
        
        x1 = (lon1 - lon_min) / (lon_max - lon_min) * 1167
        y1 = (lat_max - lat1) / (lat_max - lat_min) * 717
        
        for voisin in dicsucc[sommet]:
            lat2 = df_sommets.loc[voisin, "lat"]
            lon2 = df_sommets.loc[voisin, "lon"]
            x2 = (lon2 - lon_min) / (lon_max - lon_min) * 1167
            y2 = (lat_max - lat2) / (lat_max - lat_min) * 717
            
            #Tracer une ligne entre les voisins et le sommets
            ligne = Line(Point(x1, y1), Point(x2, y2))
            ligne.draw(win)

    id_depart = 11887639061 #La Rhune
    id_arrivee = 255240960 #Place de Sare
    
    # Calcul de Dijkstra
    resultat_dijkstra = dijkstra_visuel(id_depart, id_arrivee, win, df_sommets, lat_min, lat_max, lon_min, lon_max)
    chemin_optimal, dist_totale = reconstitution(resultat_dijkstra, id_depart, id_arrivee)

    print("Distance du chemin :" + str(dist_totale) + "mètres")

    # Tracer le chemin dijkstra 
    for i in range(len(chemin_optimal) - 1):
        #chemin optimal contient les sommets 
        sommet_actuel = chemin_optimal[i]
        sommet_suivant = chemin_optimal[i+1]
        
        # Coordonnées du sommet actuel
        lat1 = df_sommets.loc[sommet_actuel, "lat"]
        lon1 = df_sommets.loc[sommet_actuel, "lon"]
        x1 = (lon1 - lon_min) / (lon_max - lon_min) * 1167
        y1 = (lat_max - lat1) / (lat_max - lat_min) * 717
        
        # Coordonnées du sommet suivant
        lat2 = df_sommets.loc[sommet_suivant, "lat"]
        lon2 = df_sommets.loc[sommet_suivant, "lon"]
        x2 = (lon2 - lon_min) / (lon_max - lon_min) * 1167
        y2 = (lat_max - lat2) / (lat_max - lat_min) * 717
        
        # Tracer le cheminn
        ligne_chemin = Line(Point(x1, y1), Point(x2, y2))
        ligne_chemin.setOutline("blue")  
        ligne_chemin.setWidth(4)        
        ligne_chemin.draw(win)

    win.getMouse()
    win.close()

main()
        
    



