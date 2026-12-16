import os 
import sys
import glob
import pandas as pd 
import numpy as np
import chemdraw
import base64
from pathlib import Path
from morfeus import BuriedVolume
from rdkit import Chem
from networkx import Graph
from itertools import islice
parentDir = Path(__file__).resolve().parents[2]
sys.path.append(str(parentDir))
from DFTWorkflow.ionComGenerator import locateinLog
from DFTWorkflow.AlkeneFeatures.alkeneStericDougnut import alkeneSemiCylinders
from DFTWorkflow.AlkeneFeatures.alkeneSlicedOranges import alkeneSlicedOranges
from dimensionalityReduction.reactivityFeatures import boxGen
from breadthFirstSearch.radialBasedCorrelation import getCC
from reaxysProcessing.reaxysSubstrateExtractorV2 import listInputs
from morfeus import Sterimol, BuriedVolume

#Extract Steric Features from Crest raw XTB coordinates 

class CrestChemical:
    def __init__(self, name, smiles , strucFile, energyFile):
        self.name = name
        self.smiles = smiles
        self.strucFile = strucFile
        with open(strucFile , 'r') as f:
            numAtoms = int(f.readline().strip())
        self.numAtoms = numAtoms
        with open(energyFile, 'r') as f:
            counts = 0
            for line in f:
                counts += 1
        self.NumConfs = counts 
        self.energyFile = energyFile
        self.conformersHash = {}
    def getConformers(self):
        numAtoms = self.numAtoms
        def is_float(num):
            try:
                float(num)
                return True
            except ValueError:
                return False
        coordsFile = self.strucFile
        pathNameMAST = self.name
        numComs = self.NumConfs
        print(numComs)
        comCount = 0
        confHash = {}
        termMiddle = False
        atomSet = set()
        with open(coordsFile , 'r') as file:
            coordHash = None
            for idx , line in enumerate(file):
                if comCount ==numComs and coordHash is not None:
                    print(coordHash)
                    confHash[pathNameMAST + "_conf_" + str(comCount)] = {"EnergyLevel" : energyLevel , "coordinates" : coordHash}
                    termMiddle = True
                    atomIdx = 0
                    break
                elif line.strip() == str(numAtoms):#Begin
                    print("Begin")
                    if coordHash is None:#intialize
                        self.NumAtoms = int(line.strip())
                        coordHash = {}
                        atomIdx = 0
                    else: #new 3d conformer
                        print(coordHash)
                        confHash[pathNameMAST + "_conf_" + str(comCount)] = {"EnergyLevel" : energyLevel , "coordinates" : coordHash}
                        coordHash = {}
                        comCount +=1
                        #reset atomIdx for new conformer
                        atomIdx = 0
                elif line.split("         ")[0].strip()[:1].isalpha():
                    lineOptions = line.strip().split("    ")
                    atom = str(lineOptions[0])
                    atomSet.add(atom)
                    coords = [num.strip() for num in lineOptions if is_float(num.strip())]
                    print(coords)
                    coordHash[atomIdx] = [atom , 0 , float(coords[0]) , float(coords[1]) , float(coords[2])]
                    atomIdx += 1
                    #print("atom List:" , len(coordHash.keys()))
                elif is_float(line.strip()):
                    #Energy level
                    energyLevel = float(line.strip())
            if not termMiddle:
                print(coordHash)
                confHash[pathNameMAST + "_conf_" + str(comCount)] = {"EnergyLevel" : energyLevel , "coordinates" : coordHash}
                atomIdx = 0
        self.conformersHash = confHash
        self.atomSet = atomSet
    def getBoltzmannWeights(self , temperature):
        #Assume kCal/mol for energy input
        R = 0.0019872041 #kcal/mol*K
        self.boltzmannFactors = []
        for conformer , infoHash in self.conformersHash.items():
            energy = infoHash["EnergyLevel"]
            boltzmannFactor = np.exp(-energy/(R*temperature))
            self.boltzmannFactors.append(boltzmannFactor)
        #lowE index 
        lowEIndex = self.boltzmannFactors.index(max(self.boltzmannFactors))
        self.lowEIndex = lowEIndex
    def getBurriedVol(self , atoms , radList ): #atoms = { idx : ["C"  , "mn"] , ix : ["C" , "mx"]}
        burriedVolumeHash = {}
        boltzSum = sum(self.boltzmannFactors)
        for rad in radList:
            vBurrList = []
            for atom , name in atoms.items():
                symbol = name[0]
                nameStr = name[1]
                saveStr = f"{rad}_Ang_Vburr_{symbol}{nameStr}" #2.0_Ang_Vburr_Cmn
                enum = 0
                totVburr = 0
                for conformer , infoHash in self.conformersHash.items():
                    atomList = []
                    coordList = []
                    for atomIdx , coords in infoHash["coordinates"].items():
                        atomList.append(coords[0])
                        coordList.append(np.array(coords[2:5]))
                    boltzFact = self.boltzmannFactors[enum]
                    vBur = BuriedVolume(atomList ,coordList,atom,include_hs=True,radius=rad).fraction_buried_volume
                    if enum == self.lowEIndex:
                        burriedVolumeHash[f"{rad}_Ang_Vburr_{symbol}{nameStr}_lowE"] = vBur
                    enum +=1
                    weightedVbur = boltzFact * vBur
                    totVburr += weightedVbur
                avgVbur = totVburr / boltzSum
                burriedVolumeHash[saveStr] = avgVbur
                vBurrList.append(avgVbur)
            meanVburr = np.mean(vBurrList)
            deltaVburr = abs(vBurrList[0] - vBurrList[1])
            burriedVolumeHash[f"{rad}_Ang_Vburr_mean"] = meanVburr
            burriedVolumeHash[f"{rad}_Ang_Vburr_delta"] = deltaVburr
        return burriedVolumeHash
    def getCappedSemiCylinders(self , C1 , C2 , radList  , C1Neighbors , C2Neighbors):
        burriedVolumeHash = {}
        boltzSum = sum(self.boltzmannFactors)
        segmentList = ["maxSemiPi" , "minSemiPi" , "maxSemiOrth" , "minSemiOrth" , "maxCap" , "minCap" , "CburrTot"]
        cappedSemis = {segment : {r : [] for r in radList} for segment in segmentList}
        
        #C1Hash = {"0" : [x,y,z] , "1" : [[x,y,z] , [x,y,z]]  , "idx" : idx}
        for conformer , infoHash in self.conformersHash.items():
            CmaxContacts = []
            CminContacts = []
            coordHash = infoHash["coordinates"]
            for idx , coords in coordHash.items():
                if idx == C1:
                    c1_coords = np.array(coords[2:5])
                    c1Idx = idx
                elif idx == C2:
                    c2_coords = np.array(coords[2:5])
                    c2Idx = idx 
                if idx in C1Neighbors:
                    crds = np.array(coords[2:5])
                    CminContacts.append(crds) 
                if idx in C2Neighbors:
                    crds = np.array(coords[2:5])
                    CmaxContacts.append(crds) 
            C1Hash = {"0" : c1_coords , "1" : CminContacts , "idx" : c1Idx + 1}
            C2Hash = {"0" : c2_coords , "1" : CmaxContacts , "idx" : c2Idx + 1}
            for rad in radList:
                mainCylinder = alkeneSemiCylinders(C1Hash , C2Hash , rad , 0.15)
                mainCylinder.getAtoms(coordHash ,{"Nan" : "Nan"} , False)
                segmentHash = mainCylinder.getBurriedVolume(True , False)
                #Cburr = mainCylinder.getBurriedVolume(False , False)
                for segment in segmentList:
                    cappedSemis[segment][rad].append(segmentHash[segment])

        #print(cappedSemis)
        semiCylinders = {segment : {rad : (np.asarray(cappedSemis[segment][rad]) * self.boltzmannFactors).sum() / sum(self.boltzmannFactors) for rad in radList } for segment in segmentList}
        semiCylinders_lowE = {segment : {rad : cappedSemis[segment][rad][self.lowEIndex] for rad in radList } for segment in segmentList}

        Vburr_SemiCylinders ={}
        for rad in radList:
            piList = []
            piList_lowE = []
            orthList = []
            orthList_lowE = []
            capList = []
            capList_lowE = []
            for segment in segmentList:
                Vburr_SemiCylinders[f"Vbur_{segment}_{rad}"] = semiCylinders[segment][rad]
                Vburr_SemiCylinders[f"Vbur_{segment}_{rad}_lowE"] = semiCylinders_lowE[segment][rad]
                if "Pi" in segment:
                    piList.append(semiCylinders[segment][rad])
                    piList_lowE.append(semiCylinders_lowE[segment][rad])
                    if len(piList) == 2 and len(piList_lowE) == 2:
                        Vburr_SemiCylinders[f"Vbur_deltaPi_{rad}"] = np.abs(piList[0] - piList[1])
                        Vburr_SemiCylinders[f"Vbur_deltaPi_{rad}_lowE"] = np.abs(piList_lowE[0] - piList_lowE[1])
                elif "Orth" in segment:
                    orthList.append(semiCylinders[segment][rad])
                    orthList_lowE.append(semiCylinders_lowE[segment][rad])
                    if len(orthList) == 2 and len(orthList_lowE) == 2:
                        Vburr_SemiCylinders[f"Vbur_deltaOrth_{rad}"] = np.abs(orthList[0] - orthList[1])
                        Vburr_SemiCylinders[f"Vbur_deltaOrth_{rad}_lowE"] = np.abs(orthList_lowE[0] - orthList_lowE[1])
                elif "Cap" in segment:
                    capList.append(semiCylinders[segment][rad])
                    capList_lowE.append(semiCylinders_lowE[segment][rad])
                    if len(capList) == 2 and len(capList_lowE) == 2:
                        Vburr_SemiCylinders[f"Vbur_deltaCap_{rad}"] = np.abs(capList[0] - capList[1])
                        Vburr_SemiCylinders[f"Vbur_deltaCap_{rad}_lowE"] = np.abs(capList_lowE[0] - capList_lowE[1])
                else:
                    continue
        return Vburr_SemiCylinders
    def getSterimol(self , atoms , radList , cc):
        sterimolHash = {}
        boltzSum = sum(self.boltzmannFactors)
        for rad in radList:
            for atom , name in atoms.items():
                otherCarbon = cc[0] if atom == cc[1] else cc[1]
                symbol = name[0]
                saveStr = f"{symbol}_sterimol_{rad}" #C1_sterimol_2.0_B1
                enum = 0
                totB1 = 0
                totB5 = 0
                totL = 0
                for conformer , infoHash in self.conformersHash.items():
                    atomList = []
                    coordList = []
                    for atomIdx , coords in infoHash["coordinates"].items():
                        atomList.append(coords[0])
                        coordList.append(np.array(coords[2:5]))
                    boltzFact = self.boltzmannFactors[enum]
                    sterimolObj = Sterimol(atomList, coordList, int(atom + 1 ), int(otherCarbon+1)) 
                    sterimolObj.bury(method="delete", sphere_radius=float(rad))
                    B1 = sterimolObj.B_1_value
                    B5 = sterimolObj.B_5_value
                    L = sterimolObj.L_value
                    if enum == self.lowEIndex:
                        sterimolHash[f"{saveStr}_B1_lowE"] = B1
                        sterimolHash[f"{saveStr}_B5_lowE"] = B5
                        sterimolHash[f"{saveStr}_L_lowE"] = L
                    enum +=1
                    weightedB1 = boltzFact * B1
                    weightedB5 = boltzFact * B5
                    weightedL = boltzFact * L
                    totB1 += weightedB1
                    totB5 += weightedB5
                    totL += weightedL
                avgB1 = totB1 / boltzSum
                avgB5 = totB5 / boltzSum
                avgL = totL / boltzSum

                sterimolHash[f"{saveStr}_B1"] = avgB1
                sterimolHash[f"{saveStr}_B5"] = avgB5
                sterimolHash[f"{saveStr}_L"] = avgL
        return sterimolHash
    def getFirstContact(self , atoms , radList , vBurHash):
        idxCount = 0
        for conf , infoHash in self.conformersHash.items():
            coordHash = infoHash["coordinates"]
            elements = []
            coordinates = []
            for _, coords in coordHash.items():
                elements.append(str(coords[0]))
                coordinates.append(np.array(coords[2:5]))
            if idxCount == self.lowEIndex:
                c1Vbur = BuriedVolume(elements,coordinates,atoms[0],include_hs=True,radius=2.0).fraction_buried_volume
                c2Vbur = BuriedVolume(elements,coordinates,atoms[1],include_hs=True,radius=2.0).fraction_buried_volume
                if c1Vbur >= c2Vbur:
                    orientationHash = {f"C_{atoms[0]}" : "C_1" , f"C_{atoms[1]}" : "C_2"}
                else:
                    orientationHash = {f"C_{atoms[0]}" : "C_2" , f"C_{atoms[1]}" : "C_1"}
                c1 = next((k for k, v in orientationHash.items() if v == "C_1"), None)
                c2 = next((k for k, v in orientationHash.items() if v == "C_2"), None)
                c1Contacts = list(vBurHash[c1].keys())
                c2Contacts = list(vBurHash[c2].keys())
                length1 = np.linalg.norm(coordinates[c1Contacts[0]] - coordinates[c2Contacts[0]])
                length2 = np.linalg.norm(coordinates[c1Contacts[0]] - coordinates[c2Contacts[1]])
                if len(set(c1Contacts + c2Contacts)) == 3:
                    #some tricyclic things going on
                    intersection = list(set(c1Contacts) & set(c2Contacts))[0]
                    bondHash = {"face1" : [intersection] , "face2" : [contact for contact in (c1Contacts + c2Contacts) if contact != intersection]}
                elif len(set(c1Contacts + c2Contacts)) == 2:
                    intersection = list(set(c1Contacts) & set(c2Contacts))[0]
                    intersection2 = list(set(c1Contacts) & set(c2Contacts))[1]
                    bondHash = {"face1" : [intersection] , "face2" : [intersection2]}
                else:
                    if length1 < length2:
                        #1 and 1 orientations are good 
                        bondHash = {"face1" : [c1Contacts[0] , c2Contacts[0]] , "face2" : [c1Contacts[1] , c2Contacts[1]]}
                    else:
                        #1 and 2 orientations need to be switched
                        bondHash = {"face1" : [c1Contacts[0] , c2Contacts[1]] , "face2" : [c1Contacts[1] , c2Contacts[0]]}
            idxCount +=1
            for atom in vBurHash:
                for neighbor in vBurHash[atom]:
                    for rad in vBurHash[atom][neighbor]:
                        vBurHash[atom][neighbor][rad].append(BuriedVolume(elements,coordinates,int(neighbor),include_hs=True,radius=rad).fraction_buried_volume)
        vBurContactsAvg = {atom : {contact : {rad : ((np.asarray(vBurHash[atom][contact][rad])*self.boltzmannFactors).sum() / sum(self.boltzmannFactors)) for rad in vBurHash[atom][contact]} for contact in vBurHash[atom]} for atom in vBurHash}
        vBurContactslowE = {atom : {contact : {rad : vBurHash[atom][contact][rad][self.lowEIndex] for rad in vBurHash[atom][contact]} for contact in vBurHash[atom]} for atom in vBurHash}
        vBurContacts = {}
        #print(bondHash)
        for atom in vBurHash:
            orientation = orientationHash[atom]
            #print(atom)
            for contact in vBurContactsAvg[atom]:
                #print(contact)
                if contact in bondHash["face1"]:
                    face = "1"
                else:
                    face = "2"
                for rad in radList:
                    vBurContacts[f"{orientation}_{face}_{rad}"] = vBurContactsAvg[atom][contact][rad]
                    vBurContacts[f"{orientation}_{face}_{rad}_lowE"] = vBurContactslowE[atom][contact][rad]
        #print(vBurContacts)
        for rad in radList:
            avgFace1 = (vBurContacts[f"C_1_1_{rad}"] + vBurContacts[f"C_2_1_{rad}"]) /2 
            avgFace2 = (vBurContacts[f"C_1_2_{rad}"] + vBurContacts[f"C_2_2_{rad}"]) /2 
            avg1 = (vBurContacts[f"C_1_1_{rad}"] + vBurContacts[f"C_1_2_{rad}"]) /2 
            avg2 = (vBurContacts[f"C_2_1_{rad}"] + vBurContacts[f"C_2_2_{rad}"]) /2 
            vBurContacts[f"avg_Faces__1_{rad}"] = avgFace1
            vBurContacts[f"avg_Faces__2_{rad}"] = avgFace2
            vBurContacts[f"tot_Faces_{rad}"] = (avgFace1 + avgFace2)
            vBurContacts[f"delta_Faces_{rad}"] = np.abs(avgFace1-avgFace2)
            vBurContacts[f"delta_Ends_{rad}"] = np.abs(avg1-avg2)
        return vBurContacts
    def getSlicedOranges(self , C1 , C2 , radList , C1Neighbors , C2Neighbors):
        orangeData = {atom: {quad: {r: [] for r in radList} for quad in range(4)} for atom in ("C1", "C2")}

        for conf , infoHash in self.conformersHash.items():
            CmaxContacts = []
            CminContacts = []
            coordHash = infoHash["coordinates"]
            atoms = []
            idxList = []
            symbols = []
            for atomIdx , coords in coordHash.items():
                idxList.append(atomIdx)
                atoms.append(coords[2:5])
                symbols.append(coords[0])
                if atomIdx == C1:
                    c1_coords = np.array(coords[2:5])
                    c1Idx = atomIdx
                elif atomIdx == C2:
                    c2_coords = np.array(coords[2:5])
                    c2Idx = atomIdx
                if atomIdx in C1Neighbors:
                    crds = np.array(coords[2:5])
                    CminContacts.append(crds) 
                elif atomIdx in C2Neighbors:
                    crds = np.array(coords[2:5])
                    CmaxContacts.append(crds) 
            C1Hash = {"0" : c1_coords , "1" : CminContacts , "idx" : c1Idx}
            C2Hash = {"0" : c2_coords , "1" : CmaxContacts , "idx" : c2Idx}
            for rad in radList:
                alkeneOranges = alkeneSlicedOranges(C1Hash , C2Hash , rad)
                alkeneOranges.getAtoms(atoms , idxList , symbols ,{"Nan" : "Nan"} , False)
                orangeSlices = alkeneOranges.slicedOranges(True , False , False ,"alkene")

                for center in ("C1", "C2"):
                    for quad in range(4):
                        orangeData[center][quad][rad].append(
                            orangeSlices[f"{center}_quad_{quad}"]
                        )
        vburAvg = {
            center: {
                quad: {
                    r: (
                        np.asarray(orangeData[center][quad][r]) * self.boltzmannFactors
                    ).sum() /sum(self.boltzmannFactors)
                    for r in radList
                }
                for quad in range(4)
            }
            for center in ("C1", "C2")
        }
        vburLowE = {
            center: {
                quad: {
                    r: orangeData[center][quad][r][self.lowEIndex]
                    for r in radList
                }
                for quad in range(4)
            }
            for center in ("C1", "C2")
        }
        vburOrangeSlices = {}

        for center in ("C1", "C2"):
            for quad in range(4):
                for rad in radList:

                    vburOrangeSlices[
                        f"vbur{center}_slice{quad}_{rad}"
                    ] = vburAvg[center][quad][rad]

                    vburOrangeSlices[
                        f"vbur{center}_slice{quad}_{rad}_lowE"
                    ] = vburLowE[center][quad][rad]
        return vburOrangeSlices

def ETKDGFeats(featureList , alkeneID , ETKDGPath ):
    featuresMASTDF = pd.DataFrame()
    for id , smilesStr in alkeneID.items():
        #print(id,smilesStr)
        hashList = []
        cc , molec = getCC(smilesStr)
        idHash = {"SMILES" : smilesStr , "ID" : id}  
        hashList.append(idHash)   
        xyzFile = ETKDGPath / id / f"{id}.xyz"
        coordHash = {}
        #read coordinates from xyz file
        with open(xyzFile , 'r') as file:
            for idx , line in enumerate(file):
                if idx == 0:
                    numAtoms = int(line.strip())
                elif idx == 1:
                    continue
                else:
                    lineOptions = line.strip().split()
                    atom = str(lineOptions[0])
                    coords = [float(num) for num in lineOptions[1:4]]
                    coordHash[idx-2] = [atom , "0" , coords[0] , coords[1] , coords[2]]
        print("coordHash:", coordHash)

        if "%Vbur" in featureList:

            radList = [2.0,2.5 , 3.0 , 3.5]

            # Storage
            BurVolHash = {}

            elements = []
            coordinates = []
            for _, coords in coordHash.items():
                elements.append(str(coords[0]))
                coordinates.append(np.array(coords[2:5]))

            for rad in radList:
                vburC1 = BuriedVolume(elements,coordinates,int(cc[0]),include_hs=True,radius=rad).fraction_buried_volume
                vburC2 = BuriedVolume(elements,coordinates,int(cc[1]),include_hs=True,radius=rad).fraction_buried_volume
                delta = np.abs(vburC1 - vburC2)
                mean = np.mean([vburC1, vburC2])
                BurVolHash[f"{rad}_Ang_Vburr_mean"] = mean
                BurVolHash[f"{rad}_Ang_Vburr_delta"] = delta
                BurVolHash[f"{rad}_Ang_Vburr_Cmx"] = vburC2
                BurVolHash[f"{rad}_Ang_Vburr_Cmn"] = vburC1

            hashList.append(BurVolHash)
        if "firstContactVbur" in featureList:
            radList = [2.0,2.5,3.0,3.5,4.0]
            vBurHash = {}
            for i in range(len(cc)):
                alkeneCarbon = cc[i]
                otherCarbon = cc[i-1]
                #print(otherCarbon)
                atom = molec.GetAtomWithIdx(alkeneCarbon)
                neighbors = atom.GetNeighbors()
                neighborLst = [nbr.GetIdx() for nbr in neighbors if nbr.GetIdx() != otherCarbon]
                #print(neighborLst)
                vBurHash[f"C_{alkeneCarbon}"] = {neighbor : {rad :[] for rad in radList}for neighbor in neighborLst}

            elements = []
            coordinates = []
            for _, coords in coordHash.items():
                elements.append(str(coords[0]))
                coordinates.append(np.array(coords[2:5]))

            c1Vbur = BuriedVolume(elements,coordinates,int(cc[0]),include_hs=True,radius=2.0).fraction_buried_volume
            c2Vbur = BuriedVolume(elements,coordinates,int(cc[1]),include_hs=True,radius=2.0).fraction_buried_volume
            if c1Vbur >= c2Vbur:
                orientationHash = {f"C_{cc[0]}" : "C_1" , f"C_{cc[1]}" : "C_2"}
            else:
                orientationHash = {f"C_{cc[0]}" : "C_2" , f"C_{cc[1]}" : "C_1"}
            c1 = next((k for k, v in orientationHash.items() if v == "C_1"), None)
            c2 = next((k for k, v in orientationHash.items() if v == "C_2"), None)
            c1Contacts = list(vBurHash[c1].keys())
            c2Contacts = list(vBurHash[c2].keys())
            length1 = np.linalg.norm(coordinates[c1Contacts[0]] - coordinates[c2Contacts[0]])
            length2 = np.linalg.norm(coordinates[c1Contacts[0]] - coordinates[c2Contacts[1]])
            if len(set(c1Contacts + c2Contacts)) == 3:
                #some tricyclic things going on
                intersection = list(set(c1Contacts) & set(c2Contacts))[0]
                bondHash = {"face1" : [intersection] , "face2" : [contact for contact in (c1Contacts + c2Contacts) if contact != intersection]}
            elif len(set(c1Contacts + c2Contacts)) == 2:
                intersection = list(set(c1Contacts) & set(c2Contacts))[0]
                intersection2 = list(set(c1Contacts) & set(c2Contacts))[1]
                bondHash = {"face1" : [intersection] , "face2" : [intersection2]}
            else:

                if length1 < length2:
                    #1 and 1 orientations are good 
                    bondHash = {"face1" : [c1Contacts[0] , c2Contacts[0]] , "face2" : [c1Contacts[1] , c2Contacts[1]]}
                else:
                    #1 and 2 orientations need to be switched
                    bondHash = {"face1" : [c1Contacts[0] , c2Contacts[1]] , "face2" : [c1Contacts[1] , c2Contacts[0]]}
            for atom in vBurHash:
                for neighbor in vBurHash[atom]:
                    for rad in vBurHash[atom][neighbor]:
                        vBurHash[atom][neighbor][rad].append(BuriedVolume(elements,coordinates,int(neighbor),include_hs=True,radius=rad).fraction_buried_volume)
        vBurContacts = {}
        #print(bondHash)
        for atom in vBurHash:
            orientation = orientationHash[atom]
            #print(atom)
            for contact in vBurHash[atom]:
                #print(contact)
                if contact in bondHash["face1"]:
                    face = "1"
                else:
                    face = "2"
                for rad in radList:
                    vBurContacts[f"{orientation}_{face}_{rad}"] = vBurHash[atom][contact][rad][0]
        #print(vBurContacts)
        for rad in radList:
            avgFace1 = (vBurContacts[f"C_1_1_{rad}"] + vBurContacts[f"C_2_1_{rad}"]) /2 
            avgFace2 = (vBurContacts[f"C_1_2_{rad}"] + vBurContacts[f"C_2_2_{rad}"]) /2 
            avg1 = (vBurContacts[f"C_1_1_{rad}"] + vBurContacts[f"C_1_2_{rad}"]) /2 
            avg2 = (vBurContacts[f"C_2_1_{rad}"] + vBurContacts[f"C_2_2_{rad}"]) /2 
            vBurContacts[f"avg_Faces__1_{rad}"] = avgFace1
            vBurContacts[f"avg_Faces__2_{rad}"] = avgFace2
            vBurContacts[f"tot_Faces_{rad}"] = (avgFace1 + avgFace2)
            vBurContacts[f"delta_Faces_{rad}"] = np.abs(avgFace1-avgFace2)
            vBurContacts[f"delta_Ends_{rad}"] = np.abs(avg1-avg2)


        hashList.append(vBurContacts)      
        if "orangeSlices" in featureList:
            radList = [2.0,2.5,3.0]

            orangeData = {atom: {quad: {r: [] for r in radList} for quad in range(4)} for atom in ("C1", "C2")}
            g = Graph()
            for bond in molec.GetBonds():
                start, end = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
                g.add_edge(start, end)
            CminNeighbors = list(g.neighbors(cc[0]))
            CminNeighbors.remove(int(cc[1]))
            CmaxNeighbors = list(g.neighbors(cc[1]))
            CmaxNeighbors.remove(int(cc[0]))

            CmaxContacts = []
            CminContacts = []

            atoms = []
            idxList = []
            symbols = []
            atomIdx = 0
            for _, coords in coordHash.items():
                idxList.append(atomIdx)
                atoms.append(coords[2:5])
                symbols.append(coords[0])
                if atomIdx == cc[0]:
                    c1_coords = np.array(coords[2:5])
                    c1Idx = atomIdx
                elif atomIdx == cc[1]:
                    c2_coords = coords[2:5]
                    c2Idx = atomIdx
                if atomIdx in CminNeighbors:
                    crds = np.array(coords[2:5])
                    CminContacts.append(crds) 
                if atomIdx in CmaxNeighbors:
                    crds = np.array(coords[2:5])
                    CmaxContacts.append(crds) 
                atomIdx +=1
            C1Hash = {"0" : c1_coords , "1" : CminContacts , "idx" : c1Idx}
            C2Hash = {"0" : c2_coords , "1" : CmaxContacts , "idx" : c2Idx}
            for rad in radList:
                alkeneOranges = alkeneSlicedOranges(C1Hash , C2Hash , rad)
                alkeneOranges.getAtoms(atoms , idxList , symbols ,{"Nan" : "Nan"} , False)
                orangeSlices = alkeneOranges.slicedOranges(True , False , False ,"alkene")

                for center in ("C1", "C2"):
                    for quad in range(4):
                        orangeData[center][quad][rad].append(
                            orangeSlices[f"{center}_quad_{quad}"]
                        )
            vburOrangeSlices = {}

            for center in ("C1", "C2"):
                for quad in range(4):
                    for rad in radList:

                        vburOrangeSlices[
                            f"vbur{center}_slice{quad}_{rad}"
                        ] = orangeData[center][quad][rad][0]


            hashList.append(vburOrangeSlices)
        if "%VburSemiCylinders" in featureList:
            radList = [2.5 , 3.0 , 3.5]
            segmentList = ["maxSemiPi" , "minSemiPi" , "maxSemiOrth" , "minSemiOrth" , "maxCap" , "minCap" , "CburrTot"]
            cappedSemis = {segment : {r : [] for r in radList} for segment in segmentList}
            C1 = cc[1] + 1
            C2 = cc[0] + 1 
            g = Graph()
            bondHash = {}
            idx = 0
            for bond in molec.GetBonds():

                start, end = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
                bondStr = bond.GetBondType()
                #print(bondStr)
                bondHash[idx] = {"idxList" : [start , end ] , "bondType" : str(bondStr)}
                idx +=1 
                g.add_edge(start, end)
            #print(bondHash)
            CminNeighbors = list(g.neighbors(int(C1-1)))
            CminNeighbors.remove(int(C2-1))
            CmaxNeighbors = list(g.neighbors(int(C2-1)))
            CmaxNeighbors.remove(int(C1-1))
            CmaxContacts = []
            CminContacts = []
            idx = 0
            for atomIdx , coords in coordHash.items():
                atomIdx +=1
                if atomIdx == C1:
                    c1_coords = np.array(coords[2:5])
                    c1Idx = atomIdx
                elif atomIdx == C2:
                    c2_coords = coords[2:5]
                    c2Idx = atomIdx
                if (atomIdx-1) in CminNeighbors:
                    crds = np.array(coords[2:5])
                    CminContacts.append(crds) 
                if (atomIdx-1) in CmaxNeighbors:
                    crds = np.array(coords[2:5])
                    CmaxContacts.append(crds) 
            C1Hash = {"0" : c1_coords , "1" : CminContacts , "idx" : c1Idx}
            C2Hash = {"0" : c2_coords , "1" : CmaxContacts , "idx" : c2Idx}
            print(C1Hash)
            print(C2Hash)
            print("checkCoordHash" , coordHash)
            for rad in radList:
                mainCylinder = alkeneSemiCylinders(C1Hash , C2Hash , rad , 0.15)
                mainCylinder.getAtoms(coordHash ,{"Nan" : "Nan"} , False)
                segmentHash = mainCylinder.getBurriedVolume(True , False)
                #Cburr = mainCylinder.getBurriedVolume(False , False)
                for segment in segmentList:
                    cappedSemis[segment][rad].append(segmentHash[segment])

            Vburr_SemiCylinders ={}
            for rad in radList:
                piList = []
                orthList = []
                capList = []
                for segment in segmentList:
                    Vburr_SemiCylinders[f"Vbur_{segment}_{rad}"] = cappedSemis[segment][rad][0]
                    if "Pi" in segment:
                        piList.append(cappedSemis[segment][rad][0])
                        if len(piList) == 2:
                            Vburr_SemiCylinders[f"Vbur_deltaPi_{rad}"] = np.abs(piList[0] - piList[1])
                    elif "Orth" in segment:
                        orthList.append(cappedSemis[segment][rad][0])
                        if len(orthList) == 2:
                            Vburr_SemiCylinders[f"Vbur_deltaOrth_{rad}"] = np.abs(orthList[0] - orthList[1])
                    elif "Cap" in segment:
                        capList.append(cappedSemis[segment][rad][0])
                        if len(capList) == 2:
                            Vburr_SemiCylinders[f"Vbur_deltaCap_{rad}"] = np.abs(capList[0] - capList[1])
                    else:
                        continue
            hashList.append(Vburr_SemiCylinders)
        if "Sterimol" in featureList:
            radList = [2.0 , 2.5, 3.0,4.0,4.5]
            # Storage
            sterimolHash = {c : {rad : { ang : [] for ang in ["B1" , "B5" , "L"]} for rad in radList} for c in ["C1" , "C2"]}

            elements = []
            coordinates = []
            for _, coords in coordHash.items():
                elements.append(str(coords[0]))
                coordinates.append(np.array(coords[2:5]))
            for rad in radList:
                #print(C1 , C2)
                cStr = 0
                for i in range(len(cc)):
                    cStr +=1
                    cH = f"C" + str(cStr)
                    alkeneCarbon = cc[i]
                    otherCarbon = cc[i-1]
                    #print(coordinates[alkeneCarbon] , coordinates[otherCarbon])
                    sterimol_values = Sterimol(elements, coordinates, int(alkeneCarbon+1), int(otherCarbon+1)) 
                    sterimol_values.bury(method="delete", sphere_radius=float(rad))
                    L = sterimol_values.L_value
                    B1 = sterimol_values.B_1_value
                    B5 = sterimol_values.B_5_value
                    sterimolHash[cH][rad]["B1"].append(B1)
                    sterimolHash[cH][rad]["L"].append(L)
                    sterimolHash[cH][rad]["B5"].append(B5)
            sterHash = {}
            for c in ["C1" , "C2"]:
                for rad in radList:
                    for ang in ["B1" , "B5" , "L"]:
                        sterHash[f"{c}_sterimol_{rad}_{ang}"] = sterimolHash[c][rad][ang][0]

            hashList.append(sterHash)
        masterDict = {}
        for d in hashList:
            masterDict.update(d)
        df_row = pd.DataFrame([masterDict]) 
        featuresMASTDF = pd.concat([featuresMASTDF, df_row], ignore_index=True)
    return featuresMASTDF
def CRESTFeats(featureList , alkeneID , CRESTPath ):
    featuresMASTDF = pd.DataFrame()
    for id , smilesStr in alkeneID.items():
        hashList = []
        #print(id,smilesStr)
        idHash = {"SMILES" : smilesStr , "ID" : id}  
        hashList.append(idHash) 
        cc , molec = getCC(smilesStr)
        C1Neighbors = molec.GetAtomWithIdx(cc[0]).GetNeighbors()
        C1Neighbors = [nbr.GetIdx() for nbr in C1Neighbors if nbr.GetIdx() != cc[1]]
        C2Neighbors = molec.GetAtomWithIdx(cc[1]).GetNeighbors()
        C2Neighbors = [nbr.GetIdx() for nbr in C2Neighbors if nbr.GetIdx() != cc[0]]
        structFile = CRESTPath / id / f"crest_conformers.xyz"
        energyFile = CRESTPath / id / f"crest.energies"
        crestChem = CrestChemical(id , smilesStr , structFile , energyFile)
        crestChem.getConformers()
        crestChem.getBoltzmannWeights(298.15)
        if "%Vbur" in featureList:
            radList = [2.0,2.5 , 3.0 , 3.5]
            # Storage
            BurVolHash = crestChem.getBurriedVol({cc[0] : ["C" , "mn"] , cc[1] : ["C" , "mx"]} , radList)
            hashList.append(BurVolHash)
        if "firstContactVbur" in featureList:
            radList = [2.0,2.5,3.0,3.5,4.0]
            vBurHash = {}
            neighborLst = [C1Neighbors , C2Neighbors]
            for i in range(len(cc)):
                alkeneCarbon = cc[i]
                vBurHash[f"C_{alkeneCarbon}"] = {neighbor : {rad :[] for rad in radList}for neighbor in neighborLst[i]}
            firstContactHash = crestChem.getFirstContact(cc , radList , vBurHash)
            hashList.append(firstContactHash)
        if "orangeSlices" in featureList:
            radList = [2.0,2.5,3.0]
            orangeSlices = crestChem.getSlicedOranges(cc[0] , cc[1] , radList , C1Neighbors , C2Neighbors)
            hashList.append(orangeSlices)
        if "%VburSemiCylinders" in featureList:
            radList = [2.5 , 3.0 , 3.5]
            semiCylinders = crestChem.getCappedSemiCylinders(cc[0] , cc[1] , radList , C1Neighbors , C2Neighbors)
            hashList.append(semiCylinders)
        if "Sterimol" in featureList:
            radList = [2.0 , 2.5, 3.0,4.0,4.5]
            atoms = {cc[0] : ["C1"] , cc[1] : ["C2"]}
            sterimolHash = crestChem.getSterimol(atoms , radList , cc)
            hashList.append(sterimolHash)
        masterDict = {}
        for d in hashList:
            masterDict.update(d)
        df_row = pd.DataFrame([masterDict])
        featuresMASTDF = pd.concat([featuresMASTDF, df_row], ignore_index=True)
    return featuresMASTDF
if __name__ == "__main__":
    featureList = ["%Vbur" , "%VburSemiCylinders" , "Sterimol" , "firstContactVbur" , "orangeSlices"]
    alkeneCSV = Path(sys.argv[1])
    outPath = Path(sys.argv[2])
    alkeneID = {}
    for idx , row in pd.read_csv(alkeneCSV).iterrows():
        alkeneID[row["ID"]] = row["SMILES"]
    while True:
        ETKDGOrCREST = input("Are you using ETKDG or CREST coordinates? (Enter ETKDG or CREST): ")
        if ETKDGOrCREST.upper() == "ETKDG":
            break
        elif ETKDGOrCREST.upper() == "CREST":
            break
        else:
            print("Invalid input. Please enter 'ETKDG' or 'CREST'.")
    if ETKDGOrCREST.upper() == "CREST":
        crestPath = input("Enter the path to the CREST coordinates directory: ")
        crestPath = Path(crestPath)
        if not crestPath.exists():
            print(f"Error: The path {crestPath} does not exist.")
            sys.exit(1)
        if not outPath.exists():
            #Make output directory if it doesn't exist
            outPath.mkdir(parents=True, exist_ok=True)
        featuresDF = CRESTFeats(featureList , alkeneID , crestPath)
        featuresDF.to_csv(outPath / "CRESTfeatures.csv" , index=False)

    elif ETKDGOrCREST.upper() == "ETKDG":
        ETKDGPath = input("Enter the path to the ETKDG coordinates directory: ")
        ETKDGPath = Path(ETKDGPath)
        if not ETKDGPath.exists():
            print(f"Error: The path {ETKDGPath} does not exist.")
            sys.exit(1)
        if not outPath.exists():
            #Make output directory if it doesn't exist
            outPath.mkdir(parents=True, exist_ok=True)
        featuresDF = ETKDGFeats(featureList , alkeneID , ETKDGPath)
        featuresDF.to_csv(outPath / "ETKDGfeatures.csv" , index=False)
