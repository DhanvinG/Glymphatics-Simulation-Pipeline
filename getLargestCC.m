function bw_img = getLargestCC(bw_img, number_cc)

% script credit - University College London (Bradley Treeby)

arguments
    bw_img logical;
    number_cc {mustBeNumeric} = 1;
end

% find connected components
cc = bwconncomp(bw_img);
numPixels = cellfun(@numel, cc.PixelIdxList);
[~, idx] = sort(numPixels, 'descend');

% keep largest components
bw_img = false(size(bw_img));
for cc_ind = 1:min(length(idx), number_cc)
    bw_img(cc.PixelIdxList{idx(cc_ind)}) = true;
end