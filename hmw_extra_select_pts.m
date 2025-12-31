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

%nodal_point = [x(:), y(:)];
%save('nodal_point.mat', 'nodal_point');
%save('arc_points2.mat', 'arc_pts')
%save('arc_b.mat', 'arc_b')
