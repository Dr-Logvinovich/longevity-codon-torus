# Theorem L8 — Deep Toric Memory Spectrum, Algebraic Null-Tower & Evolutionary Slowdown Clock (v2.0.0-alpha2)

> **Provenance:** `2026-11-30T07:21:06Z` · **100 Species** · `zero_rng = true` · Zero free fitting parameters.

## 1. Multi-Lag Euchromatin Memory Decay (`d = 3..90 bp`), Null-Tower & Intra-Chromosome Split-Half Reliability

| Species | Life | I_nonbr(3) | I_nonbr(10) | I_nonbr(30) | I_nonbr(90) | R_mem(30/3) | Beyond-M1 % | Beyond-M2 % | Pal Share % | SplitHalf cos(M2) | SplitHalf Δ3600D |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Immortal_Jellyfish** | ∞ | 0.0060 | 0.0023 | 0.0012 | 0.0005 | 0.194 | 33.2% | 20.0% | 3.97% | 0.9900 | 0.17 pp |
| **Hydra_Immortal** | ∞ | 0.0332 | 0.0269 | 0.0190 | 0.0061 | 0.573 | 39.2% | 55.7% | 4.67% | 0.9990 | 0.17 pp |
| **Planarian_Immortal** | ∞ | 0.0165 | 0.0109 | 0.0085 | 0.0041 | 0.514 | 50.5% | 51.5% | 3.82% | 0.9988 | 0.07 pp |
| **Ocean_Quahog** | 507 yr | 0.0105 | 0.0060 | 0.0032 | 0.0013 | 0.304 | 63.4% | 45.8% | 3.29% | 0.9930 | 0.08 pp |
| **Greenland_Shark** | 400 yr | 0.0132 | 0.0081 | 0.0069 | 0.0048 | 0.525 | 48.9% | 36.4% | 2.59% | 0.9849 | 1.45 pp |
| **Rougheye_Rockfish** | 205 yr | 0.0208 | 0.0109 | 0.0047 | 0.0018 | 0.225 | 67.7% | 61.0% | 3.15% | 0.9852 | 0.88 pp |
| **Aldabra_Tortoise** | 190 yr | 0.0084 | 0.0053 | 0.0037 | 0.0024 | 0.443 | 38.2% | 26.1% | 3.05% | 0.9942 | 0.80 pp |
| **Galapagos_Tortoise** | 175 yr | 0.0081 | 0.0049 | 0.0034 | 0.0021 | 0.413 | 38.3% | 26.3% | 3.15% | 0.9946 | 0.92 pp |
| **Human_T2T** | 122.5 yr | 0.0262 | 0.0194 | 0.0134 | 0.0053 | 0.514 | 60.0% | 63.1% | 1.58% | 0.9944 | 2.07 pp |
| **Blue_Whale** | 110 yr | 0.0185 | 0.0122 | 0.0078 | 0.0049 | 0.421 | 50.0% | 58.6% | 2.23% | 0.9910 | 1.09 pp |
| **American_Lobster** | 100 yr | 0.0452 | 0.0299 | 0.0248 | 0.0110 | 0.549 | 78.3% | 121.8% | 1.96% | 0.9289 | 2.17 pp |
| **Tuatara** | 100 yr | 0.0148 | 0.0080 | 0.0041 | 0.0022 | 0.275 | 43.0% | 44.8% | 2.84% | 0.9832 | 2.10 pp |
| **Coelacanth** | 100 yr | 0.0181 | 0.0095 | 0.0049 | 0.0027 | 0.271 | 46.9% | 43.6% | 4.54% | 0.9969 | 0.64 pp |
| **Whale_Shark** | 100 yr | 0.0091 | 0.0053 | 0.0038 | 0.0020 | 0.419 | 40.5% | 28.8% | 2.50% | 0.9836 | 1.49 pp |
| **Stony_Coral** | 100 yr | 0.0063 | 0.0026 | 0.0012 | 0.0004 | 0.191 | 34.9% | 34.2% | 3.34% | 0.9778 | 2.55 pp |
| **Purple_Sea_Urchin** | 100 yr | 0.0199 | 0.0100 | 0.0044 | 0.0016 | 0.221 | 60.4% | 73.6% | 4.03% | 0.9955 | 1.04 pp |
| **Kakapo** | 90 yr | 0.0094 | 0.0046 | 0.0027 | 0.0017 | 0.283 | 49.6% | 28.7% | 2.26% | 0.9948 | 0.30 pp |
| **Australian_Lungfish** | 90 yr | 0.0094 | 0.0050 | 0.0033 | 0.0020 | 0.353 | 34.9% | 22.7% | 2.45% | 0.9916 | 1.00 pp |
| **Orca** | 90 yr | 0.0178 | 0.0135 | 0.0091 | 0.0062 | 0.511 | 51.3% | 53.7% | 2.30% | 0.8837 | 3.60 pp |
| **European_Eel** | 85 yr | 0.0223 | 0.0156 | 0.0098 | 0.0052 | 0.439 | 63.1% | 60.1% | 3.38% | 0.9869 | 0.21 pp |
| **Desert_Tortoise** | 80 yr | 0.0087 | 0.0055 | 0.0039 | 0.0026 | 0.443 | 38.0% | 26.4% | 3.06% | 0.9941 | 1.12 pp |
| **American_Alligator** | 75 yr | 0.0108 | 0.0068 | 0.0046 | 0.0032 | 0.425 | 33.4% | 27.9% | 2.90% | 0.9970 | 0.31 pp |
| **Green_Sea_Turtle** | 75 yr | 0.0084 | 0.0052 | 0.0034 | 0.0022 | 0.406 | 38.6% | 27.3% | 3.12% | 0.9960 | 0.93 pp |
| **African_Elephant** | 70 yr | 0.0133 | 0.0093 | 0.0050 | 0.0026 | 0.374 | 41.6% | 41.2% | 1.66% | 0.9809 | 3.48 pp |
| **Saltwater_Crocodile** | 70 yr | 0.0096 | 0.0057 | 0.0038 | 0.0025 | 0.399 | 34.8% | 26.6% | 3.11% | 0.9990 | 0.10 pp |
| **Great_White_Shark** | 70 yr | 0.0114 | 0.0063 | 0.0041 | 0.0024 | 0.355 | 33.7% | 25.9% | 2.26% | 0.9832 | 1.93 pp |
| **Sperm_Whale** | 70 yr | 0.0189 | 0.0132 | 0.0085 | 0.0046 | 0.450 | 52.0% | 57.5% | 2.50% | 0.9976 | 0.96 pp |
| **California_Condor** | 60 yr | 0.0110 | 0.0055 | 0.0033 | 0.0022 | 0.304 | 49.2% | 30.8% | 2.27% | 0.9966 | 0.70 pp |
| **Box_Turtle** | 60 yr | 0.0096 | 0.0056 | 0.0038 | 0.0025 | 0.400 | 40.5% | 29.9% | 3.39% | 0.9894 | 1.49 pp |
| **Chimpanzee** | 60 yr | 0.0260 | 0.0193 | 0.0134 | 0.0053 | 0.515 | 59.9% | 62.7% | 1.59% | 0.9927 | 2.75 pp |
| **Starlet_Sea_Anemone** | 60 yr | 0.0107 | 0.0057 | 0.0046 | 0.0033 | 0.429 | 67.9% | 65.0% | 3.97% | 0.8542 | 4.11 pp |
| **Horse** | 57 yr | 0.0130 | 0.0081 | 0.0054 | 0.0029 | 0.417 | 43.2% | 41.2% | 2.01% | 0.9977 | 0.49 pp |
| **Golden_Eagle** | 50 yr | 0.0111 | 0.0058 | 0.0036 | 0.0025 | 0.328 | 48.4% | 28.7% | 2.07% | 0.9934 | 0.23 pp |
| **Ostrich** | 50 yr | 0.0092 | 0.0047 | 0.0028 | 0.0020 | 0.308 | 48.2% | 29.6% | 2.67% | 0.9940 | 1.12 pp |
| **Leatherback_Turtle** | 50 yr | 0.0096 | 0.0064 | 0.0042 | 0.0026 | 0.441 | 38.6% | 29.8% | 3.01% | 0.9964 | 1.14 pp |
| **Common_Carp** | 50 yr | 0.0163 | 0.0106 | 0.0053 | 0.0021 | 0.325 | 64.6% | 63.0% | 4.73% | 0.9878 | 2.17 pp |
| **Atlantic_Halibut** | 50 yr | 0.0224 | 0.0116 | 0.0050 | 0.0009 | 0.226 | 60.8% | 58.3% | 3.59% | 0.9810 | 4.22 pp |
| **Short_Beaked_Echidna** | 50 yr | 0.0916 | 0.0639 | 0.0384 | 0.0100 | 0.419 | 90.9% | 88.2% | 2.62% | 0.9941 | 5.13 pp |
| **Freshwater_Sponge** | 50 yr | 0.0245 | 0.0153 | 0.0110 | 0.0055 | 0.448 | 43.3% | 55.1% | 4.01% | 0.9752 | 0.45 pp |
| **Painted_Turtle** | 42 yr | 0.0099 | 0.0062 | 0.0044 | 0.0030 | 0.442 | 39.5% | 29.8% | 3.08% | 0.9957 | 0.77 pp |
| **Emperor_Penguin** | 40 yr | 0.0106 | 0.0046 | 0.0025 | 0.0014 | 0.240 | 50.6% | 31.5% | 2.44% | 0.9749 | 2.07 pp |
| **Naked_Mole_Rat** | 37 yr | 0.0139 | 0.0089 | 0.0057 | 0.0032 | 0.406 | 46.1% | 46.3% | 1.92% | 0.9818 | 1.31 pp |
| **Greater_Mouse_Eared_Bat** | 37 yr | 0.0210 | 0.0138 | 0.0085 | 0.0038 | 0.403 | 48.7% | 66.7% | 3.24% | 0.9914 | 1.53 pp |
| **Common_Toad** | 36 yr | 0.0142 | 0.0072 | 0.0050 | 0.0028 | 0.356 | 62.6% | 30.4% | 2.36% | 0.9901 | 0.09 pp |
| **Rock_Pigeon** | 35 yr | 0.0106 | 0.0056 | 0.0033 | 0.0021 | 0.313 | 50.5% | 34.0% | 2.11% | 0.9972 | 1.10 pp |
| **Red_Bellied_Shortneck** | 35 yr | 0.0081 | 0.0043 | 0.0029 | 0.0020 | 0.354 | 38.4% | 26.8% | 3.34% | 0.9955 | 0.66 pp |
| **Greater_Horseshoe_Bat** | 30.5 yr | 0.0137 | 0.0100 | 0.0062 | 0.0039 | 0.455 | 47.4% | 54.2% | 2.12% | 0.9886 | 1.76 pp |
| **Chicken** | 30 yr | 0.0116 | 0.0059 | 0.0035 | 0.0020 | 0.300 | 50.5% | 33.5% | 2.14% | 0.9937 | 1.32 pp |
| **Komodo_Dragon** | 30 yr | 0.0094 | 0.0044 | 0.0021 | 0.0012 | 0.220 | 38.5% | 27.1% | 3.40% | 0.9976 | 0.48 pp |
| **African_Clawed_Frog** | 30 yr | 0.0130 | 0.0071 | 0.0044 | 0.0014 | 0.340 | 54.3% | 38.6% | 2.88% | 0.9948 | 1.76 pp |
| **Mallard_Duck** | 29 yr | 0.0142 | 0.0082 | 0.0047 | 0.0029 | 0.331 | 55.1% | 46.9% | 2.19% | 0.9954 | 1.82 pp |
| **Black_Garden_Ant** | 28.8 yr | 0.0218 | 0.0138 | 0.0079 | 0.0038 | 0.362 | 55.1% | 58.4% | 5.03% | 0.9675 | 2.52 pp |
| **Thorny_Skate** | 28 yr | 0.0213 | 0.0139 | 0.0097 | 0.0046 | 0.457 | 64.0% | 66.3% | 3.32% | 0.9857 | 3.60 pp |
| **Sterlet_Sturgeon** | 27 yr | 0.0200 | 0.0103 | 0.0060 | 0.0025 | 0.301 | 69.7% | 73.4% | 7.22% | 0.9779 | 1.06 pp |
| **Softshell_Turtle** | 25 yr | 0.0134 | 0.0071 | 0.0047 | 0.0032 | 0.352 | 47.4% | 37.9% | 3.14% | 0.9945 | 1.77 pp |
| **Axolotl** | 25 yr | 0.0063 | 0.0039 | 0.0031 | 0.0020 | 0.486 | 33.5% | 24.7% | 2.84% | 0.9907 | 0.55 pp |
| **Atlantic_Cod** | 25 yr | 0.0660 | 0.0520 | 0.0358 | 0.0127 | 0.543 | 66.4% | 196.6% | 3.74% | 0.9765 | 2.41 pp |
| **Horseshoe_Crab** | 25 yr | 0.0098 | 0.0051 | 0.0030 | 0.0017 | 0.309 | 72.6% | 62.4% | 3.97% | 0.9972 | 0.47 pp |
| **Dog** | 24 yr | 0.0253 | 0.0192 | 0.0114 | 0.0044 | 0.450 | 57.7% | 79.8% | 3.36% | 0.9944 | 1.14 pp |
| **Gray_Squirrel** | 23.6 yr | 0.0164 | 0.0105 | 0.0070 | 0.0045 | 0.427 | 47.8% | 54.6% | 2.06% | 0.9817 | 1.32 pp |
| **Egyptian_Fruit_Bat** | 23 yr | 0.0146 | 0.0095 | 0.0067 | 0.0045 | 0.457 | 49.9% | 54.6% | 2.91% | 0.9731 | 4.83 pp |
| **Platypus** | 22 yr | 0.0586 | 0.0410 | 0.0245 | 0.0069 | 0.418 | 88.2% | 83.9% | 2.17% | 0.9940 | 5.97 pp |
| **Budgerigar** | 21 yr | 0.0087 | 0.0042 | 0.0024 | 0.0014 | 0.275 | 49.8% | 27.5% | 2.27% | 0.9940 | 0.71 pp |
| **Blind_Mole_Rat** | 21 yr | 0.0161 | 0.0114 | 0.0055 | 0.0018 | 0.344 | 42.9% | 46.3% | 2.46% | 0.9604 | 0.35 pp |
| **Pacific_Oyster** | 20 yr | 0.0133 | 0.0075 | 0.0029 | 0.0007 | 0.220 | 52.1% | 40.2% | 4.61% | 0.9867 | 1.11 pp |
| **Hooded_Crow** | 20 yr | 0.0098 | 0.0050 | 0.0030 | 0.0019 | 0.305 | 49.2% | 25.8% | 1.95% | 0.9975 | 0.46 pp |
| **Elephant_Shark** | 20 yr | 0.0241 | 0.0153 | 0.0080 | 0.0043 | 0.332 | 62.8% | 59.3% | 2.32% | 0.9962 | 1.55 pp |
| **Damaraland_Mole_Rat** | 20 yr | 0.0137 | 0.0084 | 0.0048 | 0.0024 | 0.348 | 47.8% | 49.6% | 2.19% | 0.9963 | 1.74 pp |
| **Chambered_Nautilus** | 20 yr | 0.0307 | 0.0153 | 0.0112 | 0.0077 | 0.365 | 60.5% | 77.1% | 4.37% | 0.9899 | 0.26 pp |
| **Vampire_Bat** | 19.5 yr | 0.0140 | 0.0088 | 0.0054 | 0.0029 | 0.384 | 47.2% | 50.9% | 2.44% | 0.9887 | 1.46 pp |
| **Garter_Snake** | 18 yr | 0.0162 | 0.0090 | 0.0053 | 0.0025 | 0.329 | 45.2% | 47.6% | 3.45% | 0.9918 | 0.08 pp |
| **Spotted_Gar** | 18 yr | 0.0096 | 0.0051 | 0.0031 | 0.0017 | 0.323 | 66.8% | 44.9% | 5.26% | 0.9751 | 5.46 pp |
| **Koala** | 18 yr | 0.0158 | 0.0098 | 0.0043 | 0.0017 | 0.268 | 44.5% | 54.9% | 2.20% | 0.9928 | 1.60 pp |
| **Common_Marmoset** | 16.5 yr | 0.0217 | 0.0158 | 0.0112 | 0.0047 | 0.514 | 57.5% | 56.8% | 1.85% | 0.9458 | 5.30 pp |
| **Dampwood_Termite** | 15 yr | 0.0100 | 0.0036 | 0.0016 | 0.0005 | 0.163 | 83.1% | 50.2% | 1.88% | 0.9937 | 0.42 pp |
| **Two_Lined_Caecilian** | 15 yr | 0.0146 | 0.0094 | 0.0062 | 0.0036 | 0.421 | 46.5% | 43.6% | 3.46% | 0.9977 | 0.88 pp |
| **Small_Spotted_Catshark** | 15 yr | 0.0157 | 0.0099 | 0.0074 | 0.0039 | 0.473 | 52.7% | 45.3% | 2.08% | 0.9982 | 0.49 pp |
| **Crown_of_Thorns_Starfish** | 15 yr | 0.0084 | 0.0024 | 0.0012 | 0.0006 | 0.147 | 37.1% | 25.7% | 3.00% | 0.9799 | 0.85 pp |
| **Zebra_Finch** | 12 yr | 0.0104 | 0.0057 | 0.0035 | 0.0023 | 0.336 | 50.6% | 28.0% | 1.95% | 0.9976 | 0.52 pp |
| **Western_Clawed_Frog** | 12 yr | 0.0121 | 0.0078 | 0.0050 | 0.0024 | 0.414 | 55.7% | 42.5% | 3.37% | 0.9919 | 0.98 pp |
| **Pufferfish_Fugu** | 10 yr | 0.0224 | 0.0101 | 0.0046 | 0.0016 | 0.206 | 64.9% | 50.9% | 3.49% | 0.9790 | 3.47 pp |
| **Sea_Lamprey** | 10 yr | 0.0406 | 0.0258 | 0.0224 | 0.0176 | 0.553 | 85.1% | 99.0% | 2.58% | 0.6556 | 26.69 pp |
| **Wall_Lizard** | 8 yr | 0.0150 | 0.0069 | 0.0038 | 0.0018 | 0.250 | 44.6% | 36.7% | 3.51% | 0.9941 | 0.30 pp |
| **Honeybee** | 8 yr | 0.0359 | 0.0162 | 0.0102 | 0.0066 | 0.283 | 53.8% | 67.3% | 7.28% | 0.9818 | 6.20 pp |
| **Tasmanian_Devil** | 8 yr | 0.0138 | 0.0090 | 0.0038 | 0.0022 | 0.278 | 44.9% | 54.3% | 3.27% | 0.9905 | 1.17 pp |
| **Green_Anole** | 7.2 yr | 0.0131 | 0.0072 | 0.0035 | 0.0017 | 0.265 | 50.4% | 36.2% | 2.83% | 0.9957 | 1.12 pp |
| **Fire_Ant** | 7 yr | 0.0160 | 0.0117 | 0.0074 | 0.0045 | 0.461 | 48.4% | 51.7% | 6.30% | 0.9259 | 0.02 pp |
| **Japanese_Quail** | 6 yr | 0.0116 | 0.0059 | 0.0032 | 0.0018 | 0.277 | 54.1% | 38.3% | 2.11% | 0.9926 | 1.84 pp |
| **Zebrafish** | 5.5 yr | 0.0221 | 0.0163 | 0.0094 | 0.0044 | 0.428 | 72.0% | 78.8% | 5.15% | 0.9190 | 7.90 pp |
| **Gray_Opossum** | 5.1 yr | 0.0154 | 0.0096 | 0.0053 | 0.0025 | 0.342 | 46.7% | 60.6% | 2.27% | 0.9865 | 0.55 pp |
| **House_Mouse** | 4 yr | 0.0176 | 0.0127 | 0.0064 | 0.0023 | 0.364 | 42.2% | 53.1% | 2.19% | 0.9973 | 0.64 pp |
| **Common_Shrew** | 3.2 yr | 0.0236 | 0.0177 | 0.0101 | 0.0045 | 0.429 | 58.8% | 68.0% | 1.99% | 0.9946 | 0.75 pp |
| **California_Octopus** | 2 yr | 0.0709 | 0.0506 | 0.0293 | 0.0082 | 0.413 | 85.8% | 312.0% | 4.32% | 0.9971 | 2.69 pp |
| **Sea_Squirt** | 1 yr | 0.0146 | 0.0080 | 0.0039 | 0.0015 | 0.265 | 67.7% | 54.5% | 6.82% | 0.9641 | 1.64 pp |
| **Tardigrade** | 1 yr | 0.0467 | 0.0317 | 0.0194 | 0.0073 | 0.415 | 95.0% | 88.5% | 0.31% | 0.9920 | 8.07 pp |
| **Turquoise_Killifish** | 0.6 yr | 0.0270 | 0.0178 | 0.0105 | 0.0037 | 0.388 | 62.3% | 56.9% | 4.08% | 0.9854 | 1.62 pp |
| **Fruit_Fly** | 0.25 yr | 0.0149 | 0.0082 | 0.0040 | 0.0018 | 0.267 | 65.6% | 70.0% | 3.74% | 0.9909 | 1.42 pp |
| **Malaria_Mosquito** | 0.15 yr | 0.0227 | 0.0109 | 0.0035 | 0.0020 | 0.156 | 59.9% | 76.5% | 4.23% | 0.9920 | 0.18 pp |
| **Yellow_Fever_Mosquito** | 0.15 yr | 0.0068 | 0.0057 | 0.0023 | 0.0012 | 0.335 | 40.4% | 18.3% | 6.25% | 0.9951 | 0.12 pp |
| **Roundworm_Celegans** | 0.06 yr | 0.0132 | 0.0077 | 0.0045 | 0.0018 | 0.343 | 39.7% | 11.4% | 4.83% | 0.9006 | 4.11 pp |

## 2. Toric Evolutionary Slowdown Clock (Beyond-Markov-2 Drift Rate per 100 Myr)

| Species Pair | Clade | Divergence (Myr) | cos(Beyond-M2) | Toric Dist (1−cos) | Drift / 100 Myr |
|---|---|---:|---:|---:|---:|
| **Human_T2T** × **Chimpanzee** | Hominini (Human-Chimp) | 6 | 0.9999 | 0.0001 | **0.0022** |
| **Aldabra_Tortoise** × **Galapagos_Tortoise** | Testudinoidea (Giant Tortoises) | 38 | 0.9972 | 0.0028 | **0.0075** |
| **California_Condor** × **Golden_Eagle** | Aves Accipitriformes (Condor-Eagle) | 60 | 0.9933 | 0.0067 | **0.0112** |
| **American_Alligator** × **Saltwater_Crocodile** | Crocodylia (Alligator-Croc) | 85 | 0.9904 | 0.0096 | **0.0113** |
| **Aldabra_Tortoise** × **Desert_Tortoise** | Testudinoidea (Tortoises) | 55 | 0.9926 | 0.0074 | **0.0135** |
| **Aldabra_Tortoise** × **Red_Bellied_Shortneck** | Testudines (Crypt vs Pleurodira) | 210 | 0.9677 | 0.0323 | **0.0154** |
| **Kakapo** × **Budgerigar** | Aves Psittaciformes (Kakapo-Budgie) | 52 | 0.9913 | 0.0087 | **0.0168** |
| **Chicken** × **Japanese_Quail** | Aves Galliformes (Chicken-Quail) | 42 | 0.9907 | 0.0093 | **0.0221** |
| **Aldabra_Tortoise** × **Painted_Turtle** | Testudinoidea (Aldabra-Painted) | 82 | 0.9805 | 0.0195 | **0.0238** |
| **Aldabra_Tortoise** × **Box_Turtle** | Testudinoidea (Aldabra-Box) | 72 | 0.9808 | 0.0192 | **0.0266** |
| **Aldabra_Tortoise** × **Green_Sea_Turtle** | Cryptodira (Aldabra-SeaTurtle) | 110 | 0.9629 | 0.0371 | **0.0337** |
| **Aldabra_Tortoise** × **American_Alligator** | Archelosauria (Turtle-Alligator) | 255 | 0.8901 | 0.1099 | **0.0431** |
| **Chicken** × **Mallard_Duck** | Aves Galloanserae (Chicken-Duck) | 72 | 0.9659 | 0.0341 | **0.0473** |
| **Common_Carp** × **Zebrafish** | Teleostei Cypriniformes | 125 | 0.9323 | 0.0677 | **0.0541** |
| **Ostrich** × **Chicken** | Aves Crown (Ostrich-Chicken) | 105 | 0.9360 | 0.0640 | **0.0609** |
| **Stony_Coral** × **Starlet_Sea_Anemone** | Anthozoa (Coral-Anemone) | 500 | 0.6927 | 0.3073 | **0.0615** |
| **Ocean_Quahog** × **Pacific_Oyster** | Bivalvia (507y vs 20y) | 460 | 0.7008 | 0.2992 | **0.0650** |
| **Naked_Mole_Rat** × **Damaraland_Mole_Rat** | Bathyergidae (African Mole-Rats) | 31 | 0.9775 | 0.0225 | **0.0726** |
| **American_Alligator** × **Chicken** | Archosauria (Alligator-Bird) | 240 | 0.8242 | 0.1758 | **0.0733** |
| **Honeybee** × **Black_Garden_Ant** | Aculeata (Bee vs Ant) | 160 | 0.8776 | 0.1224 | **0.0765** |
| **Komodo_Dragon** × **Garter_Snake** | Squamata (Toxicofera) | 165 | 0.8659 | 0.1341 | **0.0813** |
| **Black_Garden_Ant** × **Fire_Ant** | Formicidae (Lasius vs Fire Ant) | 100 | 0.9031 | 0.0969 | **0.0969** |
| **Elephant_Shark** × **Small_Spotted_Catshark** | Chondrichthyes (Chimera-Shark) | 400 | 0.5934 | 0.4066 | **0.1016** |
| **Great_White_Shark** × **Whale_Shark** | Chondrichthyes (Lamnid-WhaleShark) | 180 | 0.8078 | 0.1922 | **0.1068** |
| **Blue_Whale** × **Orca** | Cetacea (Baleen-Toothed) | 36 | 0.9606 | 0.0394 | **0.1094** |
| **Koala** × **Tasmanian_Devil** | Marsupialia (Australian) | 60 | 0.9303 | 0.0697 | **0.1161** |
| **Aldabra_Tortoise** × **Softshell_Turtle** | Cryptodira (Aldabra-Softshell) | 160 | 0.8112 | 0.1888 | **0.1180** |
| **Wall_Lizard** × **Green_Anole** | Squamata (Lizards) | 165 | 0.8034 | 0.1966 | **0.1192** |
| **Rougheye_Rockfish** × **Turquoise_Killifish** | Teleostei (205y vs 0.6y) | 115 | 0.8591 | 0.1409 | **0.1226** |
| **Ocean_Quahog** × **California_Octopus** | Mollusca (Quahog-Octopus) | 530 | 0.3025 | 0.6975 | **0.1316** |
| **Platypus** × **Short_Beaked_Echidna** | Monotremata (Platypus-Echidna) | 55 | 0.9266 | 0.0734 | **0.1335** |
| **Tuatara** × **Green_Anole** | Lepidosauria (Tuatara-Anole) | 250 | 0.6623 | 0.3377 | **0.1351** |
| **Fruit_Fly** × **Malaria_Mosquito** | Diptera (Fly vs Anopheles) | 260 | 0.6225 | 0.3775 | **0.1452** |
| **Common_Toad** × **Axolotl** | Amphibia (Anura-Urodela) | 290 | 0.3999 | 0.6001 | **0.2069** |
| **Naked_Mole_Rat** × **House_Mouse** | Rodentia (Mole-Rat vs Mouse) | 70 | 0.8510 | 0.1490 | **0.2129** |
| **Greater_Mouse_Eared_Bat** × **Greater_Horseshoe_Bat** | Chiroptera (Myotis-Horseshoe) | 63 | 0.7947 | 0.2053 | **0.3259** |
| **Human_T2T** × **Blue_Whale** | Boreoeutheria (Human-Whale) | 94 | 0.6935 | 0.3065 | **0.3261** |
| **Human_T2T** × **House_Mouse** | Euarchontoglires | 87 | 0.7113 | 0.2887 | **0.3318** |
| **Human_T2T** × **Greater_Mouse_Eared_Bat** | Boreoeutheria (Human-Bat) | 94 | 0.6626 | 0.3374 | **0.3589** |
| **African_Clawed_Frog** × **Western_Clawed_Frog** | Amphibia Pipidae (Xenopus) | 48 | 0.8167 | 0.1833 | **0.3818** |
| **Human_T2T** × **African_Elephant** | Placentalia (Human-Elephant) | 99 | 0.5546 | 0.4454 | **0.4499** |
| **Malaria_Mosquito** × **Yellow_Fever_Mosquito** | Culicidae (Anopheles vs Aedes) | 150 | 0.2679 | 0.7321 | **0.4881** |

## 3. Theorems L5d, L8b & L8c — Metazoan Structural Invariants (Zero-RNG Exact DP)

- **THM-L8b (447/512 Isotropy Relaxation):** Exact ceiling `87.30%`; 99 non-fly species relax at `d=30 bp` to `48.3%–86.3%`, while `Fruit_Fly` dips to `29.9%` at `d=10 bp`.
- **THM-L8c (Mammalian Palindromic Depletion):** `n1=24` mammals (med `2.20%`) vs `n2=76` non-mammals (med `3.22%`), `U1=337/1824`, `r_rb=-0.630`, exact DP `p=1.08e-06`.
- **THM-L5d (Amniote Hurst Bifurcation):** `n1=47` full-chr amniotes (>100 Mb, med `0.821`) vs `n2=44` non-amniotes (med `0.669`), `r_rb=+0.673`, exact DP `p=5.21e-09`.
- **THM-L8d (Sauropsid Markov-2 Fidelity Law):** `n=16` sauropsids, `rho_S(cos_M2, Life)=+0.658`, exact permutation `p=5.61e-03`.
- **THM-L8e (Mammalian Markov-2 Overshoot Inversion):** `n1=24` mammals (med `+4.19` pp) vs `n2=52` non-mammal vertebrates (med `-10.95` pp), `r_rb=+0.838`, exact DP `p=7.21e-11`.
- **THM-L5e (COSMIC Clade Bifurcations):** Amniotes vs non-amniotes `SBS7a` UV `r_rb=+0.796` (exact DP `p=6.51e-14`), `SBS13` chiral share `r_rb=-0.764` (DP `p=1.01e-12`); Mammals vs Sauropsids (`SBS2` & `TCW` O/E) `r_rb=+0.927` (exact DP `p=1.62e-08`).

