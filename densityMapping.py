import numpy as np
import pydicom as dcm
import matplotlib.pyplot as plt
import os
import sys
from dataclasses import dataclass, field
import SimpleITK as sitk
from scipy.signal import find_peaks
import subprocess
import nibabel as nib
from scipy.stats import norm
from scipy.optimize import curve_fit

scanFolder = "/Users/thryambakganapathy/Dedsktop/stanford/lab/MRI/DICOM/25071620/10180000" #make dynamic
matlabPath = '/Applications/MATLAB_R2025b.app/bin/matlab'
ctPath = "/Users/thryambakganapathy/Desktop/stanford/lab/CT1/DICOM/00003ED1/AAF015A1/AA81189C/00008FD5"
scriptDir = os.path.dirname(os.path.abspath(__file__))
sys.path.append(scriptDir)

import validateCT # type: ignore

@dataclass
class patientProfile:
  scanArr: np.ndarray = None
  pixelDims: list = field(default_factory=list)

  t1Arr: np.ndarray = None
  t1pixelDims: list = field(default_factor=list)

  boneMask: np.ndarray = None
  softMask: np.ndarray = None
  densities: np.ndarray = None

  patientID: str = ""
  date: str = ""
  seriesDesc: str = ""
  imageDims: list = field(default_factory=list)
  sigMinMax: list = field(default_factory=list)

def scrapeEssentials(scanFolder): #get all essential information on PETRA scan from the DICOM file metadata. this includes the pixel data, the spacing data
  newPatient = patientProfile()

  #boolean flags
  foundPetra = False
  foundT1 = False

  for fName in sorted(os.listdir(scanFolder)):
    ds = dcm.dcmread(os.path.join(scanFolder, fName))
    desc = str(getattr(ds, "SeriesDescription", "")).upper()

    if ("PETRA" in desc and not foundPetra): #go into petra sequence file
      newPatient.scanArr = ds.pixel_array.astype(np.float32) #save Pixel Data array as scanArr

      #save information about pixel dimensions (within frame l x w, as well as slice depth)
      perFrameFGS = ds.PerFrameFunctionalGroupsSequence[0]
      pixelMeasures = perFrameFGS.PixelMeasuresSequence[0]
      sliceThickness = float(pixelMeasures.SliceThickness)
      pixelSpacing = [float(x) for x in pixelMeasures.PixelSpacing]
      newPatient.pixelDims = [pixelSpacing[0], pixelSpacing[1], sliceThickness]

      #update array with scan data by applying any necessary transformations
      try: 
        pixelTransforms = perFrameFGS.PixelValueTransformationSequence[0]
        scalar = float(pixelTransforms.RescaleSlope)
        shifter = float(pixelTransforms.RescaleIntercept)
      except AttributeError: 
        scalar, shifter = 1.0, 0.0

      newPatient.scanArr = (newPatient.scanArr * scalar + shifter)
      newPatient.scanArr = np.clip(newPatient.scanArr, a_min=0, a_max=None)
            
      #save metadata
      newPatient.patientID = getattr(ds, 'PatientID', "Patient X")
      newPatient.date = getattr(ds, 'SeriesDate', None)
      newPatient.seriesDesc = getattr(ds, 'SeriesDescription')
      newPatient.imageDims.append(getattr(ds, 'Rows', 0))
      newPatient.imageDims.append(getattr(ds, 'Columns', 0))
      newPatient.imageDims.append(int(getattr(ds, 'NumberOfFrames', "0")))
      newPatient.sigMinMax.append(scalar * getattr(ds, 'SmallestImagePixelValue', 0) + shifter)
      newPatient.sigMinMax.append(scalar * getattr(ds, 'LargestImagePixelValue', 500) + shifter)

      foundPetra = True
    
    elif ("T1" in desc and not foundT1):
      newPatient.t1Arr = ds.pixel_array.astype(np.float32)

      #save info about pixel dimensions, similar to what was done for PETRA processing
      perFrameFGS = ds.PerFrameFunctionalGroupsSequence[0]
      pixelMeasures = perFrameFGS.PixelMeasuresSequence[0]
      newPatient.t1PixelDims = [
          float(pixelMeasures.PixelSpacing[0]), 
          float(pixelMeasures.PixelSpacing[1]), 
          float(pixelMeasures.SliceThickness)
      ]

      #apply required transformations if needed
      try:
          pixelTransforms = perFrameFGS.PixelValueTransformationSequence[0]
          scalar = float(pixelTransforms.RescaleSlope)
          shifter = float(pixelTransforms.RescaleIntercept)
      except AttributeError:
          # Standard T1s sometimes lack rescale tags if they are native 12-bit
          scalar, shifter = 1.0, 0.0

      newPatient.t1Arr = (newPatient.t1Arr * scalar + shifter)
      newPatient.t1Arr = np.clip(newPatient.t1Arr, a_min=0, a_max=None)

      foundT1 = True
    
    if (foundPetra and foundT1):
      break

  if (not foundPetra or not foundT1):  
    print(f"missing data. petra found: {foundPetra}, t1 found: {foundT1}")

  return newPatient #instance of petraScan class will contain all of our current patient's MR scan information

#helper for debiasing
def _applyN4(array, dims):
  #convert numpy array into a SimpleITK image
  image = sitk.GetImageFromArray(array)
  image.SetSpacing((dims[0], dims[1], dims[2]))
  floatImage = sitk.Cast(image, sitk.sitkFloat32) #cast to float for math purposes

  # generate mask with a two-pass method for safety
  corrector = sitk.N4BiasFieldCorrectionImageFilter()
  corrector.SetMaximumNumberOfIterations([50, 40, 30]) 
  roughCorrected = corrector.Execute(floatImage)

  #documentation standard one-liner
  mask = sitk.OtsuThreshold(roughCorrected, 0, 1, 200)
  mask = sitk.Cast(mask, sitk.sitkUInt8)

  #final debias with mask
  corrector.SetMaximumNumberOfIterations([50, 40, 30, 20, 10])
  corrected = corrector.Execute(floatImage, mask)

  #vanish all background voxels to 0 for normalization step
  corrected = sitk.Mask(corrected, mask) 

  #return the corrected numpy array
  return sitk.GetArrayFromImage(corrected)

#remove smooth spatial gradient in raw MR scan data that arises due to proximity physics of the scanner/coils
def debias(patient):
  print("debiasing petra scan...")
  patient.scanArr = _applyN4(patient.scanArr, patient.pixelDims)
  print("petra debiased")

  if (patient.t1Arr is not None):
    print("debiasing T1 scan...")
    patient.t1Arr = _applyN4(patient.t1Arr, patient.t1pixelDims)
    print("T1 debiased")
  else:
    print("warning: missing T1 scan")
  
  return patient

#helper function for histogram normalization function
def _applyNormalization(array, plot=True, scanName='Scan'):
  #use vanishing of background voxels from debiasing to generate a head mask
  tissueMask = array[array > 0]

  # get min and max values from the head mask
  minSig = int(tissueMask.min()) 
  maxSig = int(tissueMask.max())

  histVals, edges = np.histogram(tissueMask, bins=range(minSig, maxSig + 2))
  bins = (edges[1:] + edges[:-1]) / 2

  # dynamic distance: 5% is wide enough to omit thermal noise but narrow enough to preserve tissue contrasts
  dynamicDist = max(1, int((maxSig - minSig) * 0.05)) 

  # find local maxima (peaks) in our histogram
  peaks, properties = find_peaks(histVals, distance=dynamicDist)

  # sort by tallest --> shortest peaks, and keep only top 3 for a clean plot
  sortedPeaks = sorted(peaks, key=lambda i: histVals[i], reverse=True)
  peakLocs = [bins[i] for i in sortedPeaks]

  #largest peak is the soft tissue
  refVal = peakLocs[0]

  if plot:
    plt.figure()
    plt.plot(bins, histVals)
    for loc in peakLocs:
      #color the actual anchor green, secondary peaks red
      color = 'g' if loc == refVal else 'r'
      plt.axvline(x=loc, color=color, linestyle='--', linewidth=2)
    plt.xlabel('Intensity Value')
    plt.ylabel('Count')
    plt.title(f'{scanName} Histogram (Anchor: {refVal})')
    plt.show()

  # normalize to soft tissue peak
  array = array / refVal
  print(f"{scanName} normalized to anchor: {refVal}")

  return array

#there are non-negligible differences in signal intensities across scanners/patients, and these need to be calibrated away. we do this by using
#soft tissue as a reference (1) to which all other intensities can be normalized
def normalize(patient, plot=True):
  print("normalizing petra scan...")
  patient.scanArr = _applyNormalization(patient.scanArr, plot=plot, scan_name="PETRA")
  print("normalized petra")
  
  #safety check for T1 existence
  if patient.t1Arr is not None:
      print("normalizing T1 scan...")
      patient.t1Arr = _applyNormalization(patient.t1Arr, plot=plot, scan_name="T1")
      print("normalized T1")
  else:
      print("warning: no t1 array found to normalize.")

  return patient

#create masks to differentiate applied transformations
def segmentScan(patient):
  #running matrix operations is computationally expensive in python, and MATLAB has a great SPM (Statistical Parametric Mapping) 
  # segmentation toolbox that automatically registers to an atlas and segments with knowledge of how spatial and intensity parameters map to tissue types

  bridgeDir = f'{scriptDir}/bridge/{patient.patientID}_{patient.date}' #create unique directory in bridge folder for current patient's data
  os.makedirs(bridgeDir, exist_ok=True)

  #save preprocessed petra to NIfTI for MATLAB
  petraAffine = np.diag([patient.pixelDims[0], patient.pixelDims[1], patient.pixelDims[2], 1]) #encode transformation of brain voxel array to physical space
  petraImg = nib.Nifti1Image(patient.scanArr, petraAffine)
  nib.save(petraImg, f'{bridgeDir}/petra.nii')
  #export t1 scan as well
  if patient.t1Arr is not None:
    t1Affine = np.diag([patient.t1PixelDims[0], patient.t1PixelDims[1], patient.t1PixelDims[2], 1])
    t1Img = nib.Nifti1Image(patient.t1Arr, t1Affine)
    nib.save(t1Img, f'{bridgeDir}/t1.nii')
  else:
    print("critical error: segmentation cannot be performed without a t1 scan")
    return patient

  #call MATLAB segmentation script
  segmentationPath = os.path.join(scriptDir, 'segmentation.m')
  print("segmenting...")
  subprocess.run([
    matlabPath, '-nodisplay', '-nosplash', '-batch', f"bridgeDir='{bridgeDir}';  scriptDir='{scriptDir}'; run('{segmentationPath}')"
  ])
  print("segmented")

  # load masks from directory that matlab writes to
  patient.boneMask = nib.load(f'{bridgeDir}/boneMask.nii').get_fdata().astype(bool)
  patient.softMask = nib.load(f'{bridgeDir}/softMask.nii').get_fdata().astype(bool)
  
  #avoid overlap
  patient.softMask = patient.softMask & ~patient.boneMask

  return patient

# use masks to convert the petra image to a pCT
def densityConversion(patient):

  #set background voxels to density of water at 30C -- 996 kg/m^3
  densities = np.full(patient.scanArr.shape, 996)
    
  # set soft tissue regions to 1045 kg/m^3 - generally accepted value
  densities[patient.softMask] = 1045.0

  # apply research-derived linear PETRA -> density conversion for bone voxels
  densities[patient.boneMask] = -1076.1 * patient.scanArr[patient.boneMask] + 2238.7

  patient.densities = densities

  return patient

#export density matrix to matlab
def simExport(patient):
  print("exporting density map for MATLAB")
  #recreate the physical spatial mapping (crucial for accurate physics simulations)
  affineSpace = np.diag([patient.pixelDims[0], patient.pixelDims[1], patient.pixelDims[2], 1])
  
  #package the array as a NIfTI image (cast to float32 to ensure MATLAB likes it)
  density_img = nib.Nifti1Image(patient.densities.astype(np.float32), affineSpace)
  
  #drop it in the same patient-specific bridge folder we used earlier
  bridgeDir = f'{scriptDir}/bridge/{patient.patientID}_{patient.date}'
  outPath = f'{bridgeDir}/final_density_map.nii'
  
  nib.save(density_img, outPath)
  print(f"exported successfully to: {outPath}")
  
  return outPath

#main script - create a petraScan object, and modify it by sequentially passing through above functions
initial = scrapeEssentials(scanFolder)
debiased = debias(initial)
normalized = normalize(debiased)
segmented = segmentScan(normalized)
converted = densityConversion(segmented)

validateCT.runValidation(converted, ctPath)
exportPath = simExport(converted)

print("end")