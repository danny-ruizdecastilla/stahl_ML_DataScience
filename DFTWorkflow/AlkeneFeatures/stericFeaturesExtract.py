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
        with open(strucFile, 'r') as f:
            counts = 0
            first = f.readline().strip()
            for line in f:
                line = line.strip()
                if line == first:
                    counts +=1
        self.NumAtoms = first
        self.NumConfs = counts 
        self.energyFile = energyFile
        self.conformersHash = {}
    def getConformers(self):
        def is_float(num):
            try:
                float(num)
                return True
            except ValueError:
                return False
        coordsFile = self.strucFile
        pathNameMAST = self.name
        numAtoms = self.NumAtoms
        numComs = self.NumConfs
        comCount = 0
        confHash = {}
        termMiddle = False
        atomSet = set()
        with open(coordsFile , 'r') as file:
            coordHash = None
            for idx , line in enumerate(file):
                #print(line)
                if comCount ==numComs and coordHash is not None:
                    print(coordHash)
                    confHash[pathNameMAST + "_conf_" + str(comCount)] = {"EnergyLevel" : energyLevel , "coordinates" : coordHash}
                    termMiddle = True
                    break
                elif line.strip() == str(numAtoms):#Begin
                    if coordHash is None:#intialize
                        coordHash = {}
                    else: #new 3d conformer
                        confHash[pathNameMAST + "_conf_" + str(comCount)] = {"EnergyLevel" : energyLevel , "coordinates" : coordHash}
                        coordHash = {}
                        comCount +=1
                elif line.split("         ")[0].strip()[:1].isalpha():
                    lineOptions = line.strip().split("    ")
                    atom = str(lineOptions[0])
                    atomSet.add(atom)
                    coords = [num.strip() for num in lineOptions if is_float(num.strip())]
                    coordHash[str(idx) + "," + atom] = coords
                    #print("atom List:" , len(coordHash.keys()))
                elif is_float(line.strip()):
                    #Energy level
                    energyLevel = float(line.strip())
            if not termMiddle:
                confHash[pathNameMAST + "_conf_" + str(comCount)] = {"EnergyLevel" : energyLevel , "coordinates" : coordHash}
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
                    for atoms , coords in infoHash["coordinates"].items():
                        atomList.append(atoms.split(",")[1])
                        coordList.append([float(num) for num in coords])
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
    def getCappedSemiCylinders(self , atoms , radList ):
        burriedVolumeHash = {}
        boltzSum = sum(self.boltzmannFactors)
        segmentList = ["maxSemiPi" , "minSemiPi" , "maxSemiOrth" , "minSemiOrth" , "maxCap" , "minCap" , "CburrTot"]
        cappedSemis = {segment : {r : [] for r in radList} for segment in segmentList}
        molec = Chem.MolFromSmiles(self.smiles)
        molec = Chem.AddHs(molec)
        C1Neighbors = list(molec.GetAtomWithIdx(atoms["C1"][0]).GetNeighbors())
        C1Neighbors = [nbr.GetIdx() for nbr in C1Neighbors if nbr.GetIdx() != atoms["C2"][0]]
        C2Neighbors = list(molec.GetAtomWithIdx(atoms["C2"][0]).GetNeighbors())
        C2Neighbors = [nbr.GetIdx() for nbr in C2Neighbors if nbr.GetIdx() != atoms["C1"][0]]
        
        #C1Hash = {"0" : [x,y,z] , "1" : [[x,y,z] , [x,y,z]]  , "idx" : idx}
        for conformer , infoHash in self.conformersHash.items():
            CmaxContacts = []
            CminContacts = []
            fileStr = f"{name}.log"
            idx = 0
            for _ , coords in coordHash.items():
                idx +=1
                if idx == C1:
                    c1_coords = np.array(coords[2:5])
                    c1Idx = idx
                elif idx == C2:
                    c2_coords = coords[2:5]
                    c2Idx = idx 
                if (idx-1) in CminNeighbors:
                    crds = np.array(coords[2:5])
                    CminContacts.append(crds) 
                if (idx-1) in CmaxNeighbors:
                    crds = np.array(coords[2:5])
                    CmaxContacts.append(crds) 
            C1Hash = {"0" : c1_coords , "1" : CminContacts , "idx" : c1Idx}
            C2Hash = {"0" : c2_coords , "1" : CmaxContacts , "idx" : c2Idx}
            for rad in radList:
                mainCylinder = alkeneSemiCylinders(C1Hash , C2Hash , rad , 0.15)
                mainCylinder.getAtoms(coordHash ,{"Nan" : "Nan"} , False)
                segmentHash = mainCylinder.getBurriedVolume(True , False)
                #Cburr = mainCylinder.getBurriedVolume(False , False)
                for segment in segmentList:
                    cappedSemis[segment][rad].append(segmentHash[segment])

        weights = boltzmannDF["boltzWeights"]
        SemiCylinder_lowEIdx = max(enumerate(weights), key=lambda x: x[1])[0]
        weight_sum = weights.sum()
        #print(cappedSemis)
        semiCylinders = {segment : {rad : (np.asarray(cappedSemis[segment][rad]) * weights).sum() for rad in radList } for segment in segmentList}
        semiCylinders_lowE = {segment : {rad : cappedSemis[segment][rad][SemiCylinder_lowEIdx] for rad in radList } for segment in segmentList}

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
        hashList.append(Vburr_SemiCylinders)

def ETKDGFeats(featureList , alkeneID , ETKDGPath ):
    featuresMASTDF = pd.DataFrame()
    for id , smilesStr in alkeneID.items():
        print(id,smilesStr)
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
                    coordHash[idx-1] = [atom , "0" , coords[0] , coords[1] , coords[2]]
        print(coordHash)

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
                BurVolHash[f"{rad}_Ang_Vburr_mean"] = delta
                BurVolHash[f"{rad}_Ang_Vburr_delta"] = mean
                BurVolHash[f"{rad}_Ang_Vburr_Cmx"] = vburC1
                BurVolHash[f"{rad}_Ang_Vburr_Cmn"] = vburC2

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
            g = Graph()
            for bond in molec.GetBonds():
                start, end = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
                g.add_edge(start, end)
            CminNeighbors = list(g.neighbors(cc[0]))
            CminNeighbors.remove(cc[1])
            CmaxNeighbors = list(g.neighbors(cc[1]))
            CmaxNeighbors.remove(cc[0])
            #print(CmaxNeighbors)
            #print(CminNeighbors)
            #C1Hash = {"0" : [x,y,z] , "1" : [[x,y,z] , [x,y,z]]  , "idx" : idx}

            CmaxContacts = []
            CminContacts = []
            idx = 0
            for _ , coords in coordHash.items():
                if idx == cc[0]:
                    c1_coords = np.array(coords[2:5])
                    c1Idx = idx
                elif idx == cc[1]:
                    c2_coords = coords[2:5]
                    c2Idx = idx 
                if idx in CminNeighbors:
                    crds = np.array(coords[2:5])
                    CminContacts.append(crds) 
                if idx in CmaxNeighbors:
                    crds = np.array(coords[2:5])
                    CmaxContacts.append(crds) 
                idx +=1
            C1Hash = {"0" : c1_coords , "1" : CminContacts , "idx" : c1Idx}
            C2Hash = {"0" : c2_coords , "1" : CmaxContacts , "idx" : c2Idx}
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
                    print(coordinates[alkeneCarbon] , coordinates[otherCarbon])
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
if __name__ == "__main__":
    featureList = ["%Vbur" , "%VburSemiCylinders" , "Sterimol" , "firstContactVbur" , "orangeSlices"]
    alkeneCSV = Path(sys.argv[1])
    alkeneID = {}
    for idx , row in pd.read_csv(alkeneCSV).iterrows():
        alkeneID[row["ID"]] = row["SMILES"]
    ETKDGPath = Path(sys.argv[2])
    outPath = Path(sys.argv[3])
    featuresDF = ETKDGFeats(featureList , alkeneID , ETKDGPath)
    featuresDF.to_csv(outPath / "ETKDGfeatures.csv" , index=False)
