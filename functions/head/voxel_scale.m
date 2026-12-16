function scale = voxel_scale(header, resolution_mm)
% VOXEL_SCALE  Per-axis factor from an image's voxel size to the grid resolution
%
% Images go onto the simulation grid by a scale per axis, so an image with
% anisotropic voxels (for example 0.9 x 0.898 x 0.898 mm) keeps its physical
% size on the isotropic grid.
%
% Use as:
%   scale = voxel_scale(header, resolution_mm)
%
% Input:
%   header        - NIfTI header (niftiinfo) with PixelDimensions
%   resolution_mm - grid resolution [mm]
%
% Output:
%   scale - [1x3] voxel size / resolution_mm per image axis
%
% See also: PREPROC_RESCALE_ONLY, PREPROC_ALIGN_TO_FOCAL_AXIS, HEAD_MODEL_LOAD_OR_BUILD

    arguments
        header        (1,1) struct
        resolution_mm (1,1) double {mustBePositive}
    end
    pd = double(header.PixelDimensions(:)');
    if numel(pd) < 3
        pd(end+1:3) = pd(end);   % 2D image: in-plane size for the missing axis
    end
    scale = pd(1:3) / resolution_mm;
end
