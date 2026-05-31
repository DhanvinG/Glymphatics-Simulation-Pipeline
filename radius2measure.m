function measure = radius2measure(radius, dim)

% script credit - University College London (Bradley Treeby)

arguments
    radius (1, 1) {isnumeric}
    dim (1, 1) {isnumeric, mustBeInRange(dim, 2, 3)}
end

switch dim
    case 2
        measure = pi * radius^2;
    case 3
        measure = 4/3 * pi * radius^3;
end