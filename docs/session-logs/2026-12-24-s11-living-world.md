# s11: the living world, stage 1 (2026-12-24, cloud)

Matt: checkpoint PR (done, #3), "then we can start with the alive bits".

- Applied the prototype patch (now removed from `docs/swarm/patches/`, it is in the history), fixed its open points, and looked at seeds 1, 3 and 50 on globe and map, Normal, Ultra and Draft.
- **Found by comparing presets:** seed 1 had other states and town names at Ultra than at Normal. The spec had accepted that ("half the towns change place"). Decided against it: Matt chooses worlds at Normal and bakes them finer, so people now always settle on Normal's ground, which finer worlds carry along and save. Test: `a_finer_world_has_the_same_people`.
- F12's first version still showed the legend: egui takes the picture a frame or two after the request, so the overlays stay hidden until the picture is in.
- Saving is safe against crashes now (temporary file, then rename).
- The app's time estimate was far too low since the new climate (6.6 s for Normal). Scaled by what the cloud measures now (Normal 35 s, Ultra 116 s): 18 s and 138 s for the M1. **Not measured on the Mac.**
- Noticed, not touched: the sea floor takes ~46 s of an Ultra world's 116 s.
