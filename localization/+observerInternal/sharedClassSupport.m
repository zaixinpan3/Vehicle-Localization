function relative=sharedClassSupport(mass)
% Match the map and scan mass shares before within-class normalization.
    common=min(mass./sum(mass,1),[],2);
    relative=common/max(common);
end
