function X = smooth2d(X, passes)
% Cheap separable blur using a small kernel.
k = [1 4 6 4 1];
k = k/sum(k);
for p=1:passes
    X = conv2(conv2(X, k, 'same'), k', 'same');
end
end