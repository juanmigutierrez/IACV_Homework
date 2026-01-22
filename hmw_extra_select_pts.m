%% Part 1 – Feature extraction on San Maurizio image
% Part 1.1 Read Image

%close all; clear; clc;

% Read image (put the file in the same folder as the sc  ript)
I = imread('San Maurizio.jpg');   % or .png if that's your file name
figure; imshow(I); title('Original');

%% Draw lines on image

% Draw Points (Temporal)
figure(1),imshow(I);
hold on;
[x, y] = getpts();

%non_nodal_point = [x(:), y(:)];
%save('non_nodal_point.mat', 'non_nodal_point');
