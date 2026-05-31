% script architecture credit - University College London, Bradley Treeby

% dynamic path adding
addpath(scriptDir);
addpath(fullfile(scriptDir, 'spm'));

% bridge from python script
fixedImage = fullfile(bridgeDir, 'petra.nii');  % The anchor (Density grid)
movingImage = fullfile(bridgeDir, 't1.nii');    % The anatomy (To be warped)

% --- COREGISTRATION (ESTIMATE & RESLICE) BATCH ---
clear matlabbatch;
matlabbatch{1}.spm.spatial.coreg.estwrite.ref = {[fixedImage ',1']};
matlabbatch{1}.spm.spatial.coreg.estwrite.source = {[movingImage ',1']};
matlabbatch{1}.spm.spatial.coreg.estwrite.other = {''};
matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.cost_fun = 'nmi'; % Normalized Mutual Information handles T1/PETRA inversion
matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.sep = [4 2];
matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.tol = [0.02 0.02 0.02 0.001 0.001 0.001 0.01 0.01 0.01 0.001 0.001 0.001];
matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.fwhm = [7 7];
matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.interp = 4; % 4th degree B-spline for smooth resizing
matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.wrap = [0 0 0];
matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.mask = 0;
matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.prefix = 'r';

% Run coregistration
spm('defaults', 'FMRI');
spm_jobman('initcfg')
spm_jobman('run', matlabbatch);

% call SPM for segmentation
registeredT1 = fullfile(bridgeDir, 'rt1.nii');
runSPMSegmentation(registeredT1, bridgeDir);

% convert probabilities --> binary mask
softMaskImg = niftiread(fullfile(bridgeDir, 'spm_soft_seg.nii'));
softMask = (softMaskImg > 0.5);

boneMaskImg = niftiread(fullfile(bridgeDir, 'spm_bone_seg.nii'));
boneMask = (boneMaskImg > 0.5);

% remove blots external to general head shape (largest connected component)
softMask = getLargestCC(softMask);
boneMask = getLargestCC(boneMask);

% fill holes
softMask = fillAllHoles(softMask, 3, 3);
boneMask = fillSmallHoles(boneMask, MaximumHoleRadius=100, ImCloseSphereRadius=2);

% bridge back to python
niftiwrite(single(softMask), fullfile(bridgeDir, 'softMask.nii'));
niftiwrite(single(boneMask), fullfile(bridgeDir, 'boneMask.nii'));