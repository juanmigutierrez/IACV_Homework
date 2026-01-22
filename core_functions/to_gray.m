function I = to_gray(Iin)
%TO_GRAY Convert an image to grayscale in double format (range [0,1]).
%
% Inputs:
%   Iin : image (HxW or HxWx3), uint8/uint16/double/etc.
%
% Output:
%   I  : grayscale image (HxW), double in [0,1]
%
% Note:
%   im2gray exists in newer MATLAB versions; rgb2gray is a safe fallback.
    if ndims(Iin) == 2
        I = im2double(Iin);
        return;
    end
    try
        I = im2double(im2gray(Iin));
    catch
        I = im2double(rgb2gray(Iin));
    end
end

