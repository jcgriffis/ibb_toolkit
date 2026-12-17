function get_freq_map(X, X_inc_ind, cfg)

% Generates a frequency map for the predictor data
% Joseph Griffis 2024

% Count observations with absolute values >= min_obs, the same rule used to trim X (trim_X_data), so that the
% map shows the counts that determined which predictors were included (for signed data, e.g., functional
% connectivity or network maps, counting only X >= min_obs left out negative values)
freq_map = sum(abs(X) >= cfg.min_obs,1);
nifti_out = niftiread(cfg.mask_path);
nifti_hdr = niftiinfo(cfg.mask_path);

% Write as single precision so counts are not truncated/saturated by the mask's datatype
nifti_hdr.Datatype = 'single';
nifti_hdr.BitsPerPixel = 32;
nifti_hdr.raw.dime.datatype= 16;
nifti_hdr.raw.dime.bitpix= 32;
nifti_out = single(nifti_out);

nifti_out(:) = 0;
nifti_out(cfg.mask_inds(X_inc_ind)) = freq_map;
write_nifti_output(nifti_out, 'lesion_frequency_map', nifti_hdr, cfg); 

end
