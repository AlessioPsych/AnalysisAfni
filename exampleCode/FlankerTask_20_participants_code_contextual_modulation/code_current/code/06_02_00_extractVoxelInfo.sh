#!/bin/bash

maindir="/home/fracasso/Data/openNeuro/ds001751_FlankerContextualModulation"
targetdir="derivatives/processing_afni_denoised_incongruent_congruent_tent"
outputdir="derivatives/voxelResults"

echo "$maindir"
echo "$targetdir"
echo "$outputdir"

cd "$maindir"
echo "Current folder: $PWD"

# print list of participants
\ls -d sub-* > subdirs.txt

while IFS= read -r dir; do

	cd "$maindir"

	echo "Processing directory: $dir"
		
	echo "target folder: $maindir/$targetdir/$dir.results"
		
	cd "$maindir/$targetdir/$dir.results"
	echo "Current folder: $PWD"

	echo "3dmaskdump -mask rh.Wang_2015_epiResampled_$dir.nii.gz[1] rh.Wang_2015_epiResampled_$dir.nii.gz[1] rh.Benson_Retinotopy_epiResampled_$dir.nii.gz[0..6] stats.$dir+orig stats_RT_correct_basis_1.$dir+orig TSNR.$dir+orig > rh.Wang_2015_voxelValues_$dir.1D"
	3dmaskdump -mask rh.Wang_2015_epiResampled_$dir.nii.gz[1] rh.Wang_2015_epiResampled_$dir.nii.gz[1] rh.Benson_Retinotopy_epiResampled_$dir.nii.gz[0..6] stats.$dir+orig stats_RT_correct_basis_1.$dir+orig TSNR.$dir+orig > rh.Wang_2015_voxelValues_$dir.1D
	
	mv rh.Wang_2015_voxelValues_$dir.1D $maindir/$outputdir/rh.Wang_2015_voxelValues_$dir.1D

	echo "3dmaskdump -mask lh.Wang_2015_epiResampled_$dir.nii.gz[1] lh.Wang_2015_epiResampled_$dir.nii.gz[1] lh.Benson_Retinotopy_epiResampled_$dir.nii.gz[0..6] stats.$dir+orig stats_RT_correct_basis_1.$dir+orig TSNR.$dir+orig > lh.Wang_2015_voxelValues_$dir.1D"
	3dmaskdump -mask lh.Wang_2015_epiResampled_$dir.nii.gz[1] lh.Wang_2015_epiResampled_$dir.nii.gz[1] lh.Benson_Retinotopy_epiResampled_$dir.nii.gz[0..6] stats.$dir+orig stats_RT_correct_basis_1.$dir+orig TSNR.$dir+orig > lh.Wang_2015_voxelValues_$dir.1D
	
	mv lh.Wang_2015_voxelValues_$dir.1D $maindir/$outputdir/lh.Wang_2015_voxelValues_$dir.1D

	echo "3dmaskdump -mask transformed_coll_rois_epiResampled_$dir.nii.gz[0] transformed_coll_rois_epiResampled_$dir.nii.gz[0] transformed_BensonAtlasVolume_epiResampled_$dir.nii.gz[0..5] stats.$dir+orig stats_RT_correct_basis_1.$dir+orig TSNR.$dir+orig > transformed_coll_rois_voxelValues_$dir.1D"
	3dmaskdump -mask transformed_coll_rois_epiResampled_$dir.nii.gz[0] transformed_coll_rois_epiResampled_$dir.nii.gz[0] transformed_BensonAtlasVolume_epiResampled_$dir.nii.gz[0..5] stats.$dir+orig stats_RT_correct_basis_1.$dir+orig TSNR.$dir+orig > transformed_coll_rois_voxelValues_$dir.1D
	
	mv transformed_coll_rois_voxelValues_$dir.1D $maindir/$outputdir/transformed_coll_rois_voxelValues_$dir.1D


	echo "........."
	echo "........."
	echo "........."
          
done < subdirs.txt

cd "$maindir"
echo "Current folder: $PWD"

rm subdirs.txt

