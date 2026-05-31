function img = fillSmallHoles(img, options)

% script credit - University College London (Bradley Treeby).

arguments
    img logical;
    options.ImCloseSphereRadius = 1;
    options.MaximumHoleRadius {mustBeNumeric} = 3;
end

% morphologically close the image
img = imclose(img, strel('sphere', options.ImCloseSphereRadius));

% identify the hole pixels using logical operator
filled = imfill(img, 'holes');
holes = filled & ~img;

% use bwareaopen on the holes image to eliminate small holes
bigholes = bwareaopen(holes, ceil(radius2measure(options.MaximumHoleRadius, ndims(img))));

% use logical operators to identify small holes
smallholes = holes & ~bigholes;

% use a logical operator to fill in the small holes in the original image
img = img | smallholes;