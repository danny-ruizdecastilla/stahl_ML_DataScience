#MLR workflow for combination of features
import pandas as pd
import numpy as np
#import seaborn as sns
from sklearn.model_selection import train_test_split
from sklearn.linear_model import LinearRegression
from sklearn import preprocessing
import sys
from pathlib import Path
from sklearn.preprocessing import StandardScaler
parentDir = Path(__file__).resolve().parents[1]
sys.path.append(str(parentDir))
from DFTWorkflow.pitchingATent import featureFiltering
from ml_Regression.multiExperimentRegression import encodeReactionInfo , listInputs
from dimensionalityReduction.reactivityFeatures import boxGen
def combinations(pool, r):
    n = len(pool)
    if r > n:
        return
    indices = list(range(r))

    yield tuple(pool[i] for i in indices)
    while True:
        for i in reversed(range(r)):
            if indices[i] != i + n - r:
                break
        else:
            return
        indices[i] += 1
        for j in range(i+1, r):
            indices[j] = indices[j-1] + 1
        yield tuple(pool[i] for i in indices)
def rmseCalc(fit, actual):
    sum_ = np.sum((np.array(actual) - np.array(fit))**2)
    n = len(fit)
    sumSqr = sum_ / n
    return float(np.sqrt(sumSqr))

def maeCalc(fit, actual):
    return float(np.sum(np.abs(np.array(actual) - np.array(fit))) / len(fit))
def MLR(df , yCol , paramNum , outPath , fixedCols:False , inheritHash : None):
    resultsHash = {}
    reducedX , featureLabels  = featureFiltering(outPath, df ,list(df.columns), "MLRFeats")
    if fixedCols:
        cols = list(reducedX.columns)
        boxCols = boxGen(cols)

        constIdx = listInputs(
            "Input the indices of all the columns you want to keep present in MLR\n"
            f"{boxCols}\n"
        )
        constIdx = [int(idx) for idx in constIdx]
        constCols = [cols[idx] for idx in constIdx]

        subSet = set(constCols)
        colList = [c for c in cols if c not in subSet]

        colsCombos = [
            constCols + list(combo)
            for combo in list(combinations(colList, paramNum))
        ]
    else:
        colList = tuple(reducedX.columns)
        colsCombos = list(combinations(colList , paramNum))
    if inheritHash is not None:
        print(f"Removing feature sets from consideration based on inherited data")
        print(f"Feature sets to consider: {len(colsCombos)}")
        for key , val in inheritHash.items():
            featNames = val["featNames"]
            if tuple(featNames) in colsCombos:
                colsCombos.remove(tuple(featNames))
        print(f"Removed {len(inheritHash)} feature sets from consideration based on inherited data")
        print(f"Remaining feature sets to consider: {len(colsCombos)}")
    for cols in colsCombos:
        X = reducedX[list(cols)]
        scaler = StandardScaler()
        X = scaler.fit_transform(X)
        rmseDump = []
        maeDump = []
        rmseTrain = []
        for i in range(150):
            mlr = LinearRegression()
            X_train, X_test, y_train, y_test = train_test_split(X, yCol, test_size=0.2, random_state=i)
            mlr.fit(X_train,y_train)
            y_fit = mlr.predict(X_test)
            y_fitT = mlr.predict(X_train)
            rmseTrain.append(rmseCalc(y_fitT , y_train))
            rmse = rmseCalc(y_fit , y_test)
            mae = maeCalc(y_fit , y_test)
            rmseDump.append(rmse)
            maeDump.append(mae)
        dataHash = {"rmseDump" : rmseDump , "maeDump" : maeDump , "rmseAvg" : float(np.mean(rmseDump)) , "rmseTrainAvg" : float(np.mean(rmseTrain))}
        resultStr = ""
        for col in cols:
            resultStr += f"{col}&"
        resultsHash[resultStr] = dataHash
    
    sortedResults = dict(
        sorted(
            resultsHash.items(),
            key=lambda kv: kv[1]["rmseAvg"]
        )
    )
    return sortedResults
if __name__ == "__main__":
    dfStr = str(sys.argv[1])
    numParms = int(sys.argv[2])
    outStr = str(sys.argv[3])
    multiExperiment = int(sys.argv[4])
    inheritDat = int(sys.argv[5])
    dfPath = Path(dfStr)
    outName = dfPath.stem
    outPath = Path(outStr)
    outPath.mkdir(parents=True, exist_ok=True)
    dfMain = pd.read_csv(dfStr)
    yCol = dfMain["log_k2"]
    dfMain = dfMain.drop(columns=["log_k2", "SMILES" , "ID" ])
    if multiExperiment == 1:
        dfMain = encodeReactionInfo(dfMain)
    if inheritDat == 1:
        inputDat = input("Input the path to the .dat file you want to inherit from\n")
        resultsHash = {}
        with open(inputDat, 'r') as f:
            lines = f.readlines()
            data = [line.strip().split() for line in lines]
            count = 0
            for row in data:
                if len(row) > 1:
                    featNames = row[0].split("&")
                    featNames = featNames[:-1]  # Remove the last empty string after the last '&'
                    rmse = float(row[-3].split(",")[0])
                    resultsHash[count] = {"featNames": featNames, "rmse": rmse}
                    count += 1
        MLRHash = MLR(dfMain , yCol , numParms , outPath , False , resultsHash)
        MLRFile = outPath / f"{outName}_MLR.dat"
        with MLRFile.open("w") as f:
            for key , val in MLRHash.items():
                f.write(f"{key} : {val}\n\n")
    else:
        MLRHash = MLR(dfMain , yCol , numParms , outPath , False , None)
        MLRFile = outPath / f"{outName}_MLR.dat"
        with MLRFile.open("w") as f:
            for key , val in MLRHash.items():
                f.write(f"{key} : {val}\n\n")
