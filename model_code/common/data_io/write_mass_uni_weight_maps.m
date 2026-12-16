function write_mass_uni_weight_maps(nifti_out, nifti_hdr, model_results)

if ~strcmp(model_results.cfg.model_spec, 'prop_sub')

    % Get thresholds
    fwe_thresh = get_thresh_str(model_results.cfg.fwe_thresh);
    fdr_thresh = get_thresh_str(model_results.cfg.fdr_thresh);    
    unc_thresh = get_thresh_str(model_results.cfg.unc_thresh);

    % Unthresholded coeff weight map 
    if strcmp(model_results.cfg.model_spec, 'municorr')
        nifti_out(:) = 0;
        nifti_out(model_results.cfg.mask_inds(model_results.X_ind)) = model_results.coeff;
        write_nifti_output(nifti_out, 'corr_map_unthresh', nifti_hdr, model_results.cfg);     
    end
    
    % Unthresholded t-statistic map
    nifti_out(:) = 0;
    if strcmp(model_results.cfg.model_spec, 'bmunz')
        model_results.tstat = model_results.coeff;
        stat_name = 'bmstat';
    elseif strcmp(model_results.cfg.model_spec, 'ttest')
        stat_name = 'tstat';
    else
        stat_name = 'tstat';
    end
    nifti_out(model_results.cfg.mask_inds(model_results.X_ind)) = model_results.tstat;
    write_nifti_output(nifti_out, [stat_name '_map_unthresh'], nifti_hdr, model_results.cfg);    

    % Statistics that could not be estimated (NaN, e.g., predictor collinear with the covariates) are
    % written as NaN in the unthresholded map above, but must not pass (or propagate NaN into) thresholded maps.
    % Thresholded maps are built with mask_stat_map rather than by multiplying with the mask, because
    % statistics can be infinite (Brunner-Munzel tests of groups that do not overlap) and Inf * 0 is NaN.
    % mask_stat_map also writes infinite statistics that pass as +/-(largest finite absolute statistic), with
    % a warning, so thresholded maps contain neither NaN nor Inf (the unthresholded map keeps them)
    model_results.tstat(isnan(model_results.tstat)) = 0;
    if isfield(model_results, 'coeff')
        model_results.coeff(isnan(model_results.coeff)) = 0;
    end
    
    % FWE results for theoretical p-values
    if isfield(model_results, 'coeff_vfwe_pvals')
        nifti_out(:) = 0;
        nifti_out(model_results.cfg.mask_inds(model_results.X_ind)) = mask_stat_map(model_results.tstat, model_results.coeff_vfwe_pvals < model_results.cfg.fwe_thresh, [stat_name '_vfwe' fwe_thresh]);
        write_nifti_output(nifti_out, [stat_name '_vfwe' fwe_thresh '.nii'], nifti_hdr, model_results.cfg);
        if ~strcmp(model_results.cfg.model_spec, 'munilr') && ~strcmp(model_results.cfg.model_spec, 'muniolsr') && ~strcmp(model_results.cfg.model_spec, 'bmunz') && ~strcmp(model_results.cfg.model_spec, 'ttest') && ~strcmp(model_results.cfg.model_spec, 'munimnr')
            nifti_out(:) = 0;
            nifti_out(model_results.cfg.mask_inds(model_results.X_ind)) = mask_stat_map(model_results.coeff, model_results.coeff_vfwe_pvals < model_results.cfg.fwe_thresh, ['coeff_vfwe' fwe_thresh]);
            write_nifti_output(nifti_out, ['coeff_vfwe' fwe_thresh '.nii'], nifti_hdr, model_results.cfg);      
        end
    end
    
    % FDR results for theoretical p-values
    if isfield(model_results, 'coeff_vfdr_pvals')
        nifti_out(:) = 0;
        nifti_out(model_results.cfg.mask_inds(model_results.X_ind)) = mask_stat_map(model_results.tstat, model_results.coeff_vfdr_pvals < model_results.cfg.fdr_thresh, [stat_name '_vfdr' fdr_thresh]);
        write_nifti_output(nifti_out, [stat_name '_vfdr' fdr_thresh '.nii'], nifti_hdr, model_results.cfg);
        if ~strcmp(model_results.cfg.model_spec, 'munilr') && ~strcmp(model_results.cfg.model_spec, 'muniolsr') && ~strcmp(model_results.cfg.model_spec, 'bmunz') && ~strcmp(model_results.cfg.model_spec, 'ttest')  && ~strcmp(model_results.cfg.model_spec, 'munimnr')
            nifti_out(:) = 0;
            nifti_out(model_results.cfg.mask_inds(model_results.X_ind)) = mask_stat_map(model_results.coeff, model_results.coeff_vfdr_pvals < model_results.cfg.fdr_thresh, ['coeff_vfdr' fdr_thresh]);
            write_nifti_output(nifti_out, ['coeff_vfdr' fdr_thresh '.nii'], nifti_hdr, model_results.cfg);   
        end
    end
    
    % Permutation results
    if isfield(model_results, 'perm')
        if model_results.cfg.perm.write_perm_images==1
            cd(model_results.cfg.out_dir);
            if ~isfolder('Permutation_Result_Images')
                mkdir('Permutation_Result_Images')
            end
            cd(fullfile(model_results.cfg.out_dir, 'Permutation_Result_Images'));
            % Uncorrected voxel p-values
            if model_results.cfg.perm.write_uncorrected_images == 1 && isfield(model_results.perm, 'p_coeff')
                nifti_out(:) = 0;
                nifti_out(model_results.cfg.mask_inds(model_results.X_ind)) = mask_stat_map(model_results.tstat, model_results.perm.p_coeff < model_results.cfg.unc_thresh, [stat_name '_uncp' unc_thresh]);
                write_nifti_output(nifti_out, [stat_name '_uncp' unc_thresh '.nii'], nifti_hdr, model_results.cfg);
                nifti_out(:) = 0;
                if ~any(strcmp(model_results.cfg.model_spec, {'munilr', 'muniolsr', 'munimnr', 'bmunz', 'ttest'}))
                    nifti_out(model_results.cfg.mask_inds(model_results.X_ind)) = mask_stat_map(model_results.coeff, model_results.perm.p_coeff < model_results.cfg.unc_thresh, ['coeff_uncp' unc_thresh]);
                    write_nifti_output(nifti_out, ['coeff_uncp' unc_thresh '.nii'], nifti_hdr, model_results.cfg);        
                end
            end
        
            % FWE voxel p-values
            if isfield(model_results.perm, 'fwep_coeff')
                nifti_out(:) = 0;
                nifti_out(model_results.cfg.mask_inds(model_results.X_ind)) = mask_stat_map(model_results.tstat, model_results.perm.fwep_coeff < model_results.cfg.fwe_thresh, [stat_name '_vfwe' fwe_thresh]);
                write_nifti_output(nifti_out, [stat_name '_vfwe' fwe_thresh '.nii'], nifti_hdr, model_results.cfg);
                nifti_out(:) = 0;
                if ~strcmp(model_results.cfg.model_spec, 'munilr') && ~strcmp(model_results.cfg.model_spec, 'bmunz') && ~strcmp(model_results.cfg.model_spec, 'ttest') && ~strcmp(model_results.cfg.model_spec, 'munimnr')
                    nifti_out(model_results.cfg.mask_inds(model_results.X_ind)) = mask_stat_map(model_results.coeff, model_results.perm.fwep_coeff < model_results.cfg.fwe_thresh, ['coeff_vfwe' fwe_thresh]);
                    write_nifti_output(nifti_out, ['coeff_vfwe' fwe_thresh '.nii'], nifti_hdr, model_results.cfg);        
                end
            end
            
            % FWE voxel p-values
            if isfield(model_results.perm, 'fdrp_coeff')
                nifti_out(:) = 0;
                nifti_out(model_results.cfg.mask_inds(model_results.X_ind)) = mask_stat_map(model_results.tstat, model_results.perm.fdrp_coeff < model_results.cfg.fdr_thresh, [stat_name '_vfdr' fdr_thresh]);
                write_nifti_output(nifti_out, [stat_name '_vfdr' fdr_thresh '.nii'], nifti_hdr, model_results.cfg);
                nifti_out(:) = 0;
                if ~strcmp(model_results.cfg.model_spec, 'munilr') && ~strcmp(model_results.cfg.model_spec, 'muniolsr') && ~strcmp(model_results.cfg.model_spec, 'bmunz') && ~strcmp(model_results.cfg.model_spec, 'ttest')  && ~strcmp(model_results.cfg.model_spec, 'munimnr')
                    nifti_out(model_results.cfg.mask_inds(model_results.X_ind)) = mask_stat_map(model_results.coeff, model_results.perm.fdrp_coeff < model_results.cfg.fdr_thresh, ['coeff_vfdr' fdr_thresh]);
                    write_nifti_output(nifti_out, ['coeff_vfdr' fdr_thresh '.nii'], nifti_hdr, model_results.cfg);        
                end
            end
        
            % Permutation thresholded images
            if model_results.cfg.perm.write_perm_images == 1
                cd(model_results.cfg.out_dir);
                if ~isfolder('Permutation_Result_Images')
                    mkdir('Permutation_Result_Images')
                end
                if strcmp(model_results.cfg.model_spec, 'munilr') || strcmp(model_results.cfg.model_spec, 'ttest') || strcmp(model_results.cfg.model_spec, 'muniolsr') || strcmp(model_results.cfg.model_spec, 'munimnr')
                    model_results.coeff = model_results.tstat;
                end
                cd(fullfile(model_results.cfg.out_dir, 'Permutation_Result_Images'));
                if model_results.cfg.perm.coeff_cfwe == 1
                    % Critical values for different v thresholds
                    crit_vals = fieldnames(model_results.perm.cfwe);    
                    for i = 1:length(crit_vals)
                        crit = model_results.perm.cfwe.(crit_vals{i});                          
                        if any(strcmp(model_results.cfg.model_spec, {'ttest', 'munilr', 'muniolsr', 'munimnr'}))
                            out_name = ['tstat_fwe' fwe_thresh '_v' crit_vals{i}];
                        elseif strcmp(model_results.cfg.model_spec, 'bmunz')
                            out_name = ['bmstat_fwe' fwe_thresh '_v' crit_vals{i}];
                        else
                            out_name = ['coeff_fwe' fwe_thresh '_v' crit_vals{i}];
                        end
                        if ~isfinite(crit) % no valid threshold (e.g., v exceeds the number of voxels): write a text file instead of a map that would pass every voxel
                            write_no_crit_val_file(out_name, crit_vals{i}, model_results.cfg.fwe_thresh);
                            continue
                        end
                        coeff_thresh = model_results.tstat;
                        if isfield(model_results.perm, 'tail') && strcmp(model_results.perm.tail, 'right')
                            coeff_thresh(coeff_thresh <= crit) = 0; % one-sided (positive) test
                        elseif isfield(model_results.perm, 'tail') && strcmp(model_results.perm.tail, 'left')
                            coeff_thresh(-coeff_thresh <= crit) = 0; % one-sided (negative) test
                        else
                            coeff_thresh(abs(coeff_thresh) <= crit) = 0;
                        end
                        my_coeff = mask_stat_map(model_results.coeff, coeff_thresh ~= 0, out_name);
                        nifti_out(:) = 0;
                        nifti_out(model_results.cfg.mask_inds(model_results.X_ind)) = my_coeff;
                        write_nifti_output(nifti_out, out_name, nifti_hdr, model_results.cfg);
                    end
                end
            end
        end
    end

else

    % Propotional overlap for group 0
    nifti_out(:) = 0;
    nifti_out(model_results.cfg.mask_inds(model_results.X_ind)) = model_results.overlap_g0;
    write_nifti_output(nifti_out, 'prop_overlap_g0', nifti_hdr, model_results.cfg);     

    % Propotional overlap for group 1
    nifti_out(:) = 0;
    nifti_out(model_results.cfg.mask_inds(model_results.X_ind)) = model_results.overlap_g1;
    write_nifti_output(nifti_out, 'prop_overlap_g1', nifti_hdr, model_results.cfg);     

    % Proportional subtraction
    nifti_out(:) = 0;
    nifti_out(model_results.cfg.mask_inds(model_results.X_ind)) = model_results.g1_minus_g0;
    write_nifti_output(nifti_out, 'prop_sub_g1_minus_g0', nifti_hdr, model_results.cfg);      

    if model_results.cfg.permutation == 1

        % Get thresholds
        fwe_thresh = get_thresh_str(model_results.cfg.fwe_thresh);

        % Permutation thresholded images
        if model_results.cfg.perm.write_perm_images == 1
            cd(model_results.cfg.out_dir);
            if ~isfolder('Permutation_Result_Images')
                mkdir('Permutation_Result_Images')
            end
            model_results.coeff = model_results.g1_minus_g0;
            cd(fullfile(model_results.cfg.out_dir, 'Permutation_Result_Images'));
            if model_results.cfg.perm.coeff_cfwe == 1
                % Critical values for different v thresholds
                crit_vals = fieldnames(model_results.perm.cfwe);    
                for i = 1:length(crit_vals)
                    crit = model_results.perm.cfwe.(crit_vals{i});                          
                    if ~isfinite(crit) % no valid threshold (e.g., v exceeds the number of voxels): write a text file instead of a map that would pass every voxel
                        write_no_crit_val_file(['diff_fwe' fwe_thresh '_v' crit_vals{i}], crit_vals{i}, model_results.cfg.fwe_thresh);
                        continue
                    end
                    coeff_thresh = model_results.g1_minus_g0;
                    coeff_thresh(abs(coeff_thresh) <= crit) = 0;
                    my_coeff = mask_stat_map(model_results.coeff, coeff_thresh ~= 0, ['diff_fwe' fwe_thresh '_v' crit_vals{i}]);
                    nifti_out(:) = 0;
                    nifti_out(model_results.cfg.mask_inds(model_results.X_ind)) = my_coeff;
                    write_nifti_output(nifti_out, ['diff_fwe' fwe_thresh '_v' crit_vals{i}], nifti_hdr, model_results.cfg);                    
                end
            end
        end
    end
end
