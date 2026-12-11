function write_nifti_output(img, out_name, hdr, cfg)

% Write an output map as a NIfTI file, uncompressed (.nii) or gzip-compressed (.nii.gz)
%
% The format is set by cfg.nifti_format: 'nii.gz' (default) or 'nii'. If cfg is omitted or has no
% nifti_format field (e.g., results saved by earlier versions), maps are written as .nii.gz.
% Any .nii/.nii.gz extension in out_name is replaced by the selected one.
% Joseph Griffis 2024

if nargin < 4
    cfg = [];
end
compress = ~strcmp(get_nifti_format(cfg), 'nii');

% niftiwrite adds the extension (.nii, or .nii.gz when compressed)
out_name = regexprep(out_name, '\.nii(\.gz)?$', '', 'ignorecase');
niftiwrite(img, out_name, hdr, 'Compressed', compress);

end

function nifti_format = get_nifti_format(cfg)
nifti_format = 'nii.gz';
if isstruct(cfg) && isfield(cfg, 'nifti_format') && ~isempty(cfg.nifti_format)
    nifti_format = lower(regexprep(char(cfg.nifti_format), '^\.', '')); % accept '.nii' / '.nii.gz' as well
    if ~any(strcmp(nifti_format, {'nii', 'nii.gz'}))
        error('cfg.nifti_format must be ''nii.gz'' or ''nii''');
    end
end
end
