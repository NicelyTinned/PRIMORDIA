-- Intracellular reaction graph in normalized model units. This is deliberately
-- coarse-grained: it tracks pathway dependencies and redox carriers, not atom balance.
local REACTION_NETWORK = {
    { name="Glycerol entry", trait="glycerol_use", substrate="glycerol", product="pyruvate", vmax=0.20, km=0.14, atp=0.13, nadh=0.16 },
    { name="Pentose entry", trait="ribose_use", substrate="ribose", product="pyruvate", vmax=0.12, km=0.12, atp=0.08, nadh=0.08 },
    { name="Pentose phosphate oxidation", trait="pentose_phosphate", substrate="glucose6P", product="ribose", vmax=0.12, km=0.10, atp=0.00, nadh=0.00, nadph=0.24 },
    { name="Pyruvate oxidation", trait="pyruvate_oxidation", substrate="pyruvate", product="acetylCoA", vmax=0.18, km=0.10, atp=0.02, nadh=0.30, cofactor="coa", cofactor_cost=0.08, coa_delta=-0.05 },
    { name="Lactate fermentation", trait="lactate_fermentation", substrate="pyruvate", product="lactate", vmax=0.21, km=0.12, atp=0.08, nadh=-0.10 },
    { name="Lactate oxidation", trait="lactate_fermentation", substrate="lactate", product="pyruvate", vmax=0.10, km=0.16, atp=0.03, nadh=0.07 },
    { name="Acetate activation", trait="acetate_activation", substrate="acetate", product="acetylCoA", vmax=0.13, km=0.13, atp=-0.07, nadh=0.00, cofactor="coa", cofactor_cost=0.06, coa_delta=-0.04 },
    { name="Citrate synthase", trait="tca_cycle", substrate="oxaloacetate", co_substrate="acetylCoA", product="citrate", vmax=0.12, km=0.09, atp=-0.018, nadh=0.00, coa_delta=0.08 },
    { name="Citrate isomerization", trait="tca_cycle", substrate="citrate", product="isocitrate", vmax=0.095, km=0.10, atp=0.00, nadh=0.00 },
    { name="Isocitrate oxidation", trait="tca_cycle", substrate="isocitrate", product="alphaKetoglutarate", vmax=0.105, km=0.09, atp=0.045, nadh=0.18 },
    { name="Alpha-ketoglutarate oxidation", trait="tca_cycle", substrate="alphaKetoglutarate", product="succinate", vmax=0.085, km=0.10, atp=0.00, nadh=0.16, gtp=0.12, coa_delta=0.06 },
    { name="Succinate dehydrogenase", trait="succinate_oxidation", substrate="succinate", product="fumarate", vmax=0.10, km=0.10, atp=0.02, nadh=0.00, fadh2=0.12, requires_fad=true },
    { name="Fumarase", trait="succinate_oxidation", substrate="fumarate", product="malate", vmax=0.10, km=0.10, atp=0.00, nadh=0.00 },
    { name="Malate dehydrogenase", trait="malate_oxidation", substrate="malate", product="oxaloacetate", vmax=0.10, km=0.09, atp=0.00, nadh=0.11 },
    { name="Formate oxidation", trait="formate_oxidation", substrate="formate", product="CO2", vmax=0.18, km=0.08, atp=0.13, nadh=0.28 },
    { name="Ethanol oxidation", trait="ethanol_oxidation", substrate="ethanol", product="acetaldehyde", vmax=0.14, km=0.10, atp=0.06, nadh=0.13 },
    { name="Acetaldehyde oxidation", trait="aldehyde_oxidation", substrate="acetaldehyde", product="acetate", vmax=0.12, km=0.08, atp=0.05, nadh=0.16 },
    { name="Glutamate catabolism", trait="amino_acid_catabolism", substrate="glutamate", product="pyruvate", vmax=0.09, km=0.12, atp=0.04, nadh=0.08 },
    { name="Urea hydrolysis", trait="urea_hydrolysis", substrate="urea", product="ammonium", vmax=0.14, km=0.10, atp=0.00, nadh=0.00 },
}

return REACTION_NETWORK
