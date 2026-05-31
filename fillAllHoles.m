function img = fillAllHoles(img, dilationSize, dims)

% script credit - University College London (Bradley Treeby).

arguments
    img logical;
    dilationSize {mustBeNumeric} = 3;
    dims {mustBeNumeric} = [1, 2, 3];
end

% dilate image
if ndims(img) == 3
    img = imdilate(img, strel('sphere', dilationSize));
else
    img = imdilate(img, strel('disk', dilationSize));
end

% sweep through 2D planes in the specified Cartesian direction filling the
% holes using imfill
for dim_ind = 1:length(dims)
    dim = dims(dim_ind);
    for layer_ind = 1:size(img, dim)
        switch dim
            case 1
                img(layer_ind, :, :) = imfill(squeeze(img(layer_ind, :, :)), 'holes');
            case 2
                img(:, layer_ind, :) = imfill(squeeze(img(:, layer_ind, :)), 'holes');
            case 3
                img(:, :, layer_ind) = imfill(squeeze(img(:, :, layer_ind)), 'holes');
        end
    end
end

% erode image
if ndims(img) == 3
    img = imerode(img, strel('sphere', dilationSize));
else
    img = imerode(img, strel('disk', dilationSize));
end