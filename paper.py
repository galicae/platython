paper = {
    28: ['DN220613-c1-g2 | OPN4 | (K04255 r-opsin)',
         'DN209267-c2-g2 | NA | (7 transmembrane receptor (rhodopsin family))',
         'DN228674-c10-g1 | ARRB1 | (arrestin)',
         "DN216355-c3-g1 | AFMID | (Catalyzes the hydrolysis of N-formyl-L-kynurenine to L- kynureni",
         "DN224480-c0-g1 | KMO | (Catalyzes the hydroxylation of L-kynurenine (L-Kyn) to form 3-hy",
         "DN224480-c0-g5 | KMO | (Catalyzes the hydroxylation of L-kynurenine (L-Kyn) to form 3-hy",
         'DN227747-c1-g1 | LHX2 | (LIM homeobox 2)',
         'DN231550-c5-g3 | ONECUT1 | (one cut homeobox)',
         ]
}

neurons_emapper = ['DN231839-c5-g1 | CAC | (Ca-chan-IQ)',
                    'DN231945-c7-g1 | UNC-104 | (Required for presynaptic maturation, has a role in axonal transp',
                    'DN214263-c1-g2 | SYAP1 | (Synapse associated protein 1)',
                    'DN227535-c9-g1 | CADPS | (Ca -dependent secretion activator)',
                    'DN224868-c3-g3 | SYT1 | (C2 domain)',
                    'DN231632-c3-g1 | NCAM2 | (Neural cell adhesion molecule 2)',
                    'DN231484-c2-g1 | GRIK2 | (Glutamate receptor, ionotropic, kainate)',
                    'DN226256-c2-g1 | KCNK13 | (Potassium channel subfamily K member)',
                    'DN230198-c1-g1 | CELF1 | (CUGBP, Elav-like family member 1)',
                    'DN228044-c5-g2 | CHAT | (choline O-acetyltransferase)',
                    'DN231550-c5-g3 | ONECUT1 | (one cut homeobox)',
                    'DN227216-c2-g1 | DISP1 | (dispatched homolog)',
                    'DN228047-c3-g1 | KHC | (KISc)',
                    'DN231037-c2-g2 | SLC8A1 | (Solute carrier family 8 sodium calcium exchanger member)',
                    'DN231826-c6-g1 | TRPGAMMA | (Transient receptor ion channel II)',
                    'DN212063-c0-g2 | SHAL | (potassium voltage-gated channel)',
                    'DN229459-c1-g1 | SYT7 | (synaptotagmin VII)',
                    'DN227001-c4-g2 | INX3 | (gap junction hemi-channel activity)',
                    'DN220593-c0-g1 | CALX | (Sodium calcium exchanger)',
                    'DN229915-c1-g1 | KCNC4 | (potassium voltage-gated channel, Shaw-related subfamily, member)',
                    'DN219546-c1-g1 | CAC | (Ca-chan-IQ)',
                    'DN215591-c0-g2 | TRPC1 | (Transient receptor potential cation channel subfamily C member)',
                    'DN225454-c2-g1 | SK | (Calcium-activated SK potassium channel)']

chosen_tfs = ['DN194797_c1_g1', 'DN194797_c1_g3', 'DN195652_c1_g1', 'DN195861_c3_g1', 'DN196491_c2_g2', 'DN197057_c0_g4', 'DN197344_c0_g6', 'DN198737_c0_g1', 'DN199210_c5_g1', 'DN199523_c1_g1', 'DN199523_c1_g2', 'DN199763_c0_g1', 'DN200681_c0_g2', 'DN200846_c0_g1', 'DN201114_c1_g1', 'DN201489_c0_g1', 'DN202387_c0_g1', 'DN203318_c1_g5', 'DN203637_c1_g1', 'DN205325_c0_g2', 'DN205325_c0_g2', 'DN206623_c0_g4', 'DN206742_c2_g1', 'DN209788_c0_g1', 'DN209841_c1_g2', 'DN210062_c0_g1', 'DN210062_c2_g1', 'DN210094_c0_g1', 'DN211677_c0_g3', 'DN212875_c3_g1', 'DN214300_c0_g1', 'DN215050_c3_g4', 'DN215649_c0_g1', 'DN215835_c0_g2', 'DN216369_c0_g1', 'DN217795_c1_g4', 'DN217730_c0_g1', 'DN218240_c3_g2', 'DN218321_c1_g1', 'DN218784_c1_g1', 'DN219527_c0_g1', 'DN219646_c0_g1', 'DN219861_c1_g1', 'DN220121_c2_g1', 'DN220400_c1_g3', 'DN220894_c0_g1', 'DN221104_c1_g2', 'DN221236_c2_g3', 'DN222254_c1_g1', 'DN222388_c0_g1', 'DN222627_c1_g2', 'DN222795_c1_g2', 'DN223164_c0_g3', 'DN223325_c1_g1', 'DN223726_c0_g1', 'DN223952_c1_g2', 'DN225421_c1_g1', 'DN225686_c2_g1', 'DN225882_c3_g1', 'DN226210_c2_g2', 'DN226210_c2_g6', 'DN226219_c3_g1', 'DN226219_c3_g2', 'DN226880_c0_g2', 'DN227138_c0_g1', 'DN227487_c0_g2', 'DN227779_c3_g2', 'DN227895_c2_g1', 'DN228035_c1_g1', 'DN228235_c4_g2', 'DN228319_c6_g2', 'DN228512_c3_g2', 'DN228731_c5_g1', 'DN228851_c5_g1', 'DN228862_c7_g1', 'DN228925_c4_g3', 'DN229139_c8_g3', 'DN229198_c4_g1', 'DN229244_c4_g1', 'DN229590_c7_g1', 'DN229767_c4_g1', 'DN229942_c4_g1', 'DN229952_c6_g1', 'DN230516_c6_g1', 'DN231230_c2_g1', 'DN231545_c4_g1', 'DN232003_c6_g1']

pigment = ["DN208802_c0_g1",
            "DN208802_c0_g2",
            "DN208802_c0_g3",
            "DN216355_c3_g1",
            "DN224480_c0_g1",
            "DN224480_c0_g5",
            "DN181211_c1_g7",
            "DN202255_c1_g1"]