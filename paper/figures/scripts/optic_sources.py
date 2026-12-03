"""Archived optic spectra of record and their md5 (S2 track "figures").

The A5_APPENDIX dict is a verbatim transcription (by a parser, 3 Dec 2026) of Appendix A of
reports/s2_20261202/inventory/A5_spectra_sources.md (md5 7b445972114bc7d1603e492c0d074300): directory, and for
each linear component ij (file, md5) and each SHG component ijk (ChiTotRe file, ChiTotRe md5, ChiTotIm md5).
Every read goes through figcommon.checked(): md5 = this inventory value AND = the MD5SUMS list archived next to
the files. The SA_ClO4 nbs1518 band-trend run is not in Appendix A; its expected md5s are those of the archived
list MD5SUMS.w2 (inventory section 4.2: 86 OK / 0 bad) and are re-read from that list at run time.

Reading recipe (A5 section 3): ChiTot column 1 = hbar omega of the fundamental (eV), column 3 = pm/V of R+AR
(do_antiresonant .FALSE.), so d = chi/2 = 0.25 x column 3 (trap I-1); |d| = modulus of Re + i Im (I-3);
linopt block 2 = Re eps, block 1 = Im eps; principal n from the 3x3 Re eps eigenvalues (I-5); split runs are
merged by component (I-6).
"""
import os
import re
import numpy as np
from figcommon import ARCH, checked

A5_APPENDIX = {'A.1 KDP_a_Fdd2 - production_ar1083 optic_hse': {'dir': '/root/sulfa-nlo-archive/piserver/ar1083/KDP_a_Fdd2/production_ar1083',
                                                  'lin': {'11': ('optic_hse_0001_0001-linopt.out', '30f3dcd3c67a5ec0c7bbf44ed5437686'),
                                                          '12': ('optic_hse_0001_0002-linopt.out', 'c75c20485dfc9723ad4bde9d8d22ed40'),
                                                          '13': ('optic_hse_0001_0003-linopt.out', 'dca0ae2cfd3eb5d14489b6256be76b66'),
                                                          '22': ('optic_hse_0002_0002-linopt.out', '0e5c792158ebfc4b768e2135444181eb'),
                                                          '23': ('optic_hse_0002_0003-linopt.out', 'f7ba7b1d7b99a4f87eeeb9af497e2098'),
                                                          '33': ('optic_hse_0003_0003-linopt.out', 'ddf8965cdbecc605b29d5606c840aea1')},
                                                  'shg': {'113': ('optic_hse_0001_0001_0003-ChiTotRe.out',
                                                                  'd391a576bb03b515f00299f529b9dd19',
                                                                  '07129172329a4f443b3eea2e90870901'),
                                                          '223': ('optic_hse_0002_0002_0003-ChiTotRe.out',
                                                                  '63b14c97a7af3af8a9d257279c1990e3',
                                                                  '0b5af94887b4bca02998d62eae358d6a'),
                                                          '311': ('optic_hse_0003_0001_0001-ChiTotRe.out',
                                                                  '9fea2b9cca382afb2dd6d8ccacd42cbc',
                                                                  '9e5ace235a37f643b02dcbf4f6eff478'),
                                                          '322': ('optic_hse_0003_0002_0002-ChiTotRe.out',
                                                                  '28d692fcd9d934d740d8dcc0c0e2e6a9',
                                                                  '9c6b167f492f584165879d06e38f9bc1'),
                                                          '333': ('optic_hse_0003_0003_0003-ChiTotRe.out',
                                                                  '2e6f2843d1d13231cda0cf5b995eb0b1',
                                                                  '238836cb41139708f6b27c7b4df826b1')}},
 'A.10 SA_SO4 - v4 msi_reruns_ar1083 optic_hse': {'dir': '/root/sulfa-nlo-archive/msi/v4_reruns/SA_SO4/run/optic_hse',
                                                  'lin': {'11': ('optic_hse_0001_0001-linopt.out', 'b2ff806d8c0c1a640ec177edf6ead14b'),
                                                          '12': ('optic_hse_0001_0002-linopt.out', '664ccb0c1be6e2f36859a86dba739399'),
                                                          '13': ('optic_hse_0001_0003-linopt.out', '762b7058dd9835379151cd12c2c352b4'),
                                                          '22': ('optic_hse_0002_0002-linopt.out', '33ddcda793d94b04a11b7164fb689e87'),
                                                          '23': ('optic_hse_0002_0003-linopt.out', '908472d70889edb14b9a9b48ab84445e'),
                                                          '33': ('optic_hse_0003_0003-linopt.out', '12946fa14f31285d1ef128a62ea19bea')},
                                                  'shg': {}},
 'A.2 KDP_b_ice - production_ar1083 optic_hse (split)': {'dir': '/root/sulfa-nlo-archive/piserver/ar1083/KDP_b_ice/production_ar1083',
                                                         'lin': {'11': ('optic_hse_lin11_0001_0001-linopt.out', '652ea8a64c7d66835d43f73bf8270c84'),
                                                                 '12': ('optic_hse_lin12_0001_0002-linopt.out', '88fda311ab6f0029bcb0e640cf905ce5'),
                                                                 '13': ('optic_hse_lin13_0001_0003-linopt.out', 'c7d9a5ed764c1a65dedd04a9b38f35c4'),
                                                                 '22': ('optic_hse_lin22_0002_0002-linopt.out', '86e40918cbb533a726e01ad17324a0a1'),
                                                                 '23': ('optic_hse_lin23_0002_0003-linopt.out', 'f7c640327415e324df0738b590a397bb'),
                                                                 '33': ('optic_hse_lin33_0003_0003-linopt.out', '853a219f92836cd2fa612ae8e477e034')},
                                                         'shg': {'123': ('optic_hse_shg123_0001_0002_0003-ChiTotRe.out',
                                                                         '54584084a756ab6e66c0f9e115b19893',
                                                                         'ba6d30d1cae2133ad24270c45f30c453'),
                                                                 '213': ('optic_hse_shg213_0002_0001_0003-ChiTotRe.out',
                                                                         'ef5e815630283b4fa4ca531b675e1774',
                                                                         'f191b3719317c4e344debfef64247129'),
                                                                 '312': ('optic_hse_shg312_0003_0001_0002-ChiTotRe.out',
                                                                         'b53ec82eae992540e91aa42215c213a2',
                                                                         'd9a1ba07676996c0e4fae3b3e661e086')}},
 'A.3 KDP_c_midH - production_ar1083 optic_hse': {'dir': '/root/sulfa-nlo-archive/piserver/ar1083/KDP_c_midH/production_ar1083',
                                                  'lin': {'11': ('optic_hse_0001_0001-linopt.out', '9fe73097370bb948db7332acbdae72c1'),
                                                          '12': ('optic_hse_0001_0002-linopt.out', '4b0c8b7d3854dc7f158d6b0ebe920a7a'),
                                                          '13': ('optic_hse_0001_0003-linopt.out', '2c31b32956a50577cc22763bfbbcf160'),
                                                          '22': ('optic_hse_0002_0002-linopt.out', 'ac40527f2a7183a07f8da130c872212a'),
                                                          '23': ('optic_hse_0002_0003-linopt.out', 'ca2d7abaf1ae190f16abf6408148b6eb'),
                                                          '33': ('optic_hse_0003_0003-linopt.out', '8865cb854c66be7b6c1abd8b0c340bed')},
                                                  'shg': {'123': ('optic_hse_0001_0002_0003-ChiTotRe.out',
                                                                  'a124265fd67c8eef7b797c5b25c5fdc4',
                                                                  '785ba240cb09dd10ce364bacaf77f5c8'),
                                                          '213': ('optic_hse_0002_0001_0003-ChiTotRe.out',
                                                                  '70387842569c6aa1c35e3e251aa793b8',
                                                                  'ce2516a6f4c41ed12abf3cf5984212cc'),
                                                          '312': ('optic_hse_0003_0001_0002-ChiTotRe.out',
                                                                  'b5ea27da1cdb0b5e65181074f3454e0b',
                                                                  '4e35276ee6a184b025eb4ae94df1422f')}},
 'A.4 SA_NO3 - production_ar1083 optic_hse': {'dir': '/root/sulfa-nlo-archive/skdt/s1/ar1083/SA_NO3/production_ar1083',
                                              'lin': {'11': ('optic_hse_0001_0001-linopt.out', '5c9dad76aca238ba53c8789884693547'),
                                                      '12': ('optic_hse_0001_0002-linopt.out', '82465b1f3fdd699dc49945c7fe00215e'),
                                                      '13': ('optic_hse_0001_0003-linopt.out', 'd5aef8dfeaff9214aed0df7e814a3718'),
                                                      '22': ('optic_hse_0002_0002-linopt.out', '36a45ffdcabf6b63d93088286ab15219'),
                                                      '23': ('optic_hse_0002_0003-linopt.out', '41543a0a67f5dc8691f2bb5b2e18545d'),
                                                      '33': ('optic_hse_0003_0003-linopt.out', '9875e0d9f888abd95e51bcf540533790')},
                                              'shg': {'111': ('optic_hse_0001_0001_0001-ChiTotRe.out',
                                                              'bdf3bb38f10e2fa826f819d49650e2f9',
                                                              '3622ede57863298f99521804e0ebc1da'),
                                                      '113': ('optic_hse_0001_0001_0003-ChiTotRe.out',
                                                              '00e0e48fe217b186951b020eb8100022',
                                                              '2f7220f3ed5465f2dbeae76d5bcfe58a'),
                                                      '122': ('optic_hse_0001_0002_0002-ChiTotRe.out',
                                                              '4b9fa18f08e8ac197552dbecbe5a2f81',
                                                              '99376677ead4f204a8bfd4a77b87ce5e'),
                                                      '133': ('optic_hse_0001_0003_0003-ChiTotRe.out',
                                                              '66dd4afaea37307d3a71b158da03c2cf',
                                                              '30c971239d8a442776a3fcc956a19eab'),
                                                      '212': ('optic_hse_0002_0001_0002-ChiTotRe.out',
                                                              '6ce6cd29c60cc467d4881a519a7b65c0',
                                                              '631f83e8e9074f74fbb9534d5531e250'),
                                                      '223': ('optic_hse_0002_0002_0003-ChiTotRe.out',
                                                              'ab739b02cb5827bbd0d08b760de924f6',
                                                              '2bcad954b5c825b83741ce37c95f4f9a'),
                                                      '311': ('optic_hse_0003_0001_0001-ChiTotRe.out',
                                                              '0dc89023099e2ca636619e0121625d80',
                                                              'de9e41ad07986b496ca362a6f121b51d'),
                                                      '313': ('optic_hse_0003_0001_0003-ChiTotRe.out',
                                                              '7718eb5a11c2e8712fb4714ae9bbde0b',
                                                              '3836cd1ff73b3ece4c9f9355e1291cd9'),
                                                      '322': ('optic_hse_0003_0002_0002-ChiTotRe.out',
                                                              '5b1940e0f78e2f8b00b45b8fa4d867b8',
                                                              '175aad82be87da58f17ec4eac9ce9d16'),
                                                      '333': ('optic_hse_0003_0003_0003-ChiTotRe.out',
                                                              'ec3ad0279c6fa9df50c0ca98ddbabe71',
                                                              '23787b22bda81cea1a7ec9cbf7c905f0')}},
 'A.5 SA_NO3 - optb88_ar1083 optic_hse (item 3.6)': {'dir': '/root/sulfa-nlo-archive/skdt/s8/item36/final/item36/SA_NO3/optb88_ar1083/optic_hse',
                                                     'lin': {'11': ('optic_hse_0001_0001-linopt.out', '1ab3d5851b5b2606c19a6e009cf47109'),
                                                             '12': ('optic_hse_0001_0002-linopt.out', '4ca580564e2ec040a9a2e126f0307712'),
                                                             '13': ('optic_hse_0001_0003-linopt.out', '948cc45e15c04903c3e50abae554a3ee'),
                                                             '22': ('optic_hse_0002_0002-linopt.out', 'a2fae57924ec47038f78fac16576d4b7'),
                                                             '23': ('optic_hse_0002_0003-linopt.out', '4b49cc431561ce400378ff61ca22ddfe'),
                                                             '33': ('optic_hse_0003_0003-linopt.out', '2e34d086388161531ab7052c7910ff4b')},
                                                     'shg': {'111': ('optic_hse_0001_0001_0001-ChiTotRe.out',
                                                                     '3934e29389e0aaf49e31a269ac7a9138',
                                                                     'af3921d3ba5b06046fa2c00ecadbbce8'),
                                                             '113': ('optic_hse_0001_0001_0003-ChiTotRe.out',
                                                                     '5cbbf2eafdc21883ee16f80e5572ed6f',
                                                                     'b7aefa438985b0c876f83ad161d09f10'),
                                                             '122': ('optic_hse_0001_0002_0002-ChiTotRe.out',
                                                                     '7ce279ad10c1eedbb2ab78c3260586dc',
                                                                     '99b05ec1792b87a235105b831f75113a'),
                                                             '133': ('optic_hse_0001_0003_0003-ChiTotRe.out',
                                                                     '2d143992fcb6fd3e93c54f0448026166',
                                                                     '0b42a4083e1ba4787a52efd63602f479'),
                                                             '212': ('optic_hse_0002_0001_0002-ChiTotRe.out',
                                                                     '285cbe3c46b4a3c8c817e3339a260daa',
                                                                     'aeb901d6459758784fa35ec2e846ae13'),
                                                             '223': ('optic_hse_0002_0002_0003-ChiTotRe.out',
                                                                     'a9b9fdb895a537888e54c740d9d8fce3',
                                                                     '1f831f1fd847b0edbe19b5135bc135b1'),
                                                             '311': ('optic_hse_0003_0001_0001-ChiTotRe.out',
                                                                     '51e5f0e5e9a41773707cb98ad40f54c8',
                                                                     '1bb2e88820ce8a529f3dc6c3597981ac'),
                                                             '313': ('optic_hse_0003_0001_0003-ChiTotRe.out',
                                                                     '931c38e8c5f160c8fbd481f3ba3714f1',
                                                                     '9fa7d3d911fd599d6a3cfdb3fa0cb325'),
                                                             '322': ('optic_hse_0003_0002_0002-ChiTotRe.out',
                                                                     '0e6a7cb2f09f14ca33eff68cbdefc342',
                                                                     '28e6668ee99d29fdfc5caf446ae1595e'),
                                                             '333': ('optic_hse_0003_0003_0003-ChiTotRe.out',
                                                                     '19419aed4bb34d13cefd8282eadca5e6',
                                                                     '7676c8b87239a4f9e7244a364928bf34')}},
 'A.6 SA_H2PO4 - production_ar1083 optic_hse': {'dir': '/root/sulfa-nlo-archive/msi/ar1083/SA_H2PO4/production_ar1083',
                                                'lin': {'11': ('optic_hse_0001_0001-linopt.out', 'e88a76bd03d4a033bebb4e61a949be3c'),
                                                        '12': ('optic_hse_0001_0002-linopt.out', '4a5deb54270ae12f05ee325f1114c08b'),
                                                        '13': ('optic_hse_0001_0003-linopt.out', 'a5bda723026a46c9410d2d325f7f98b7'),
                                                        '22': ('optic_hse_0002_0002-linopt.out', 'f901f816db7bdefecf1aaf73a1c21e0b'),
                                                        '23': ('optic_hse_0002_0003-linopt.out', 'e8b11fb12c1e67d28980ae25622503f3'),
                                                        '33': ('optic_hse_0003_0003-linopt.out', 'f407f9316af277af449cf34b313b251b')},
                                                'shg': {'111': ('optic_hse_0001_0001_0001-ChiTotRe.out',
                                                                'f97f25a7f23f4aea51f87fde0485eb2b',
                                                                '9ad492d6917faca40399674c69d331cc'),
                                                        '113': ('optic_hse_0001_0001_0003-ChiTotRe.out',
                                                                '0d9d477fbf313f425d197ae1a6eecbd9',
                                                                '2db8f602443a62f97e9259514f0603bf'),
                                                        '122': ('optic_hse_0001_0002_0002-ChiTotRe.out',
                                                                'ce07b2d1e41d34d4abb4456de578da62',
                                                                'b38baec2440eb0175829d0180ecb9015'),
                                                        '133': ('optic_hse_0001_0003_0003-ChiTotRe.out',
                                                                '4e178c1ae2db87a83880e14001062cfd',
                                                                'b4437985f42d8953fcfbd1dd7a8ea82c'),
                                                        '212': ('optic_hse_0002_0001_0002-ChiTotRe.out',
                                                                '071be5e8f925bea2b602d7686f4993f9',
                                                                '57f298956ee971e2bfc2bcf31b2b8cec'),
                                                        '223': ('optic_hse_0002_0002_0003-ChiTotRe.out',
                                                                'dd42b8282505d937efc975b734194b5e',
                                                                '5880fccbebcb2ad5fe223fa7e70496e7'),
                                                        '311': ('optic_hse_0003_0001_0001-ChiTotRe.out',
                                                                '30d4f25e46b4967765c51994d46d97bc',
                                                                '88d77d1d8b431e93a2db7ce6f48f1f57'),
                                                        '313': ('optic_hse_0003_0001_0003-ChiTotRe.out',
                                                                'e7d1780ccc47efd66f5cb39afa4e37be',
                                                                '6f929ef0491d7b788dcfed464bbcd398'),
                                                        '322': ('optic_hse_0003_0002_0002-ChiTotRe.out',
                                                                '6a74a468d8fa12f6ef356a1a20a40463',
                                                                '943c6f3a773bafbc48ebee20cf3bb315'),
                                                        '333': ('optic_hse_0003_0003_0003-ChiTotRe.out',
                                                                'a1086fa7676da5f3258ae56544f98e26',
                                                                '56deef5c2e1bc1d1c37cbc1f96a82a19')}},
 'A.7 SA_H2PO4 - nb14_ar1083 optic_hse_nbs1288 (split)': {'dir': '/root/sulfa-nlo-archive/skdt/s2/runs/ar1083/SA_H2PO4/nb14_ar1083',
                                                          'lin': {'11': ('optic_hse_nbs1288_lin11_0001_0001-linopt.out',
                                                                         'a215d7501ce2b2878c5ef14bf42ec21b'),
                                                                  '12': ('optic_hse_nbs1288_lin12_0001_0002-linopt.out',
                                                                         '74895ba41dc7bb567b468ee295a46aea'),
                                                                  '13': ('optic_hse_nbs1288_lin13_0001_0003-linopt.out',
                                                                         'b8929aaabdc747b0af5f37f3b356b319'),
                                                                  '22': ('optic_hse_nbs1288_lin22_0002_0002-linopt.out',
                                                                         '621be8782da1f0fb3b135779e5c18b3b'),
                                                                  '23': ('optic_hse_nbs1288_lin23_0002_0003-linopt.out',
                                                                         '964d678983b8de4a04dbdd3a55fb1dbe'),
                                                                  '33': ('optic_hse_nbs1288_lin33_0003_0003-linopt.out',
                                                                         'd2c551d47295e19e5b0effc3cf3f8c07')},
                                                          'shg': {'111': ('optic_hse_nbs1288_shg111_0001_0001_0001-ChiTotRe.out',
                                                                          'bd16a6dec74fec89347ef74add42cd5d',
                                                                          'b2cb975aac3a2fce3d308a59cadc4153'),
                                                                  '113': ('optic_hse_nbs1288_shg113_0001_0001_0003-ChiTotRe.out',
                                                                          '260c4259ede8820841a9b4bea084368d',
                                                                          '96aa860070dcbbd079569af8f31ed96f'),
                                                                  '122': ('optic_hse_nbs1288_shg122_0001_0002_0002-ChiTotRe.out',
                                                                          'eadcb937df7b33eebcd8b44d78305759',
                                                                          '246dd24e525c2ce7012668b54b826bd8'),
                                                                  '133': ('optic_hse_nbs1288_shg133_0001_0003_0003-ChiTotRe.out',
                                                                          '9ff32f8873b10d3c2e7c4cd928796900',
                                                                          'a93e913e8fd09201329661aeeb22e733'),
                                                                  '212': ('optic_hse_nbs1288_shg212_0002_0001_0002-ChiTotRe.out',
                                                                          '2c22ecf487d2bb6b817c064121fe7171',
                                                                          'b9a71c64ddf9cc1532a0b9d8f132bad4'),
                                                                  '223': ('optic_hse_nbs1288_shg223_0002_0002_0003-ChiTotRe.out',
                                                                          'b81d4ce77fabb792306c3207fbefe502',
                                                                          '84e50d3036701d7888f22fcdb0f5951f'),
                                                                  '311': ('optic_hse_nbs1288_shg311_0003_0001_0001-ChiTotRe.out',
                                                                          '78a5efe848775fbfa2fe8e448bdb95f0',
                                                                          'c44fd361f0c1811801bfc0f7abaf30c2'),
                                                                  '313': ('optic_hse_nbs1288_shg313_0003_0001_0003-ChiTotRe.out',
                                                                          '6d9504ba297c6f471d11909ab59e5298',
                                                                          '3b5e7fa74f3631e37ab2324c39f0fafa'),
                                                                  '322': ('optic_hse_nbs1288_shg322_0003_0002_0002-ChiTotRe.out',
                                                                          '803446b933fb61d4588f2eceb846b19c',
                                                                          'c4106928afcc21995d86478ab6878f2f'),
                                                                  '333': ('optic_hse_nbs1288_shg333_0003_0003_0003-ChiTotRe.out',
                                                                          'cec1ef3b3530b627242c9f0e38f336d0',
                                                                          'f91e92315290d301962dbd202a51707e')}},
 'A.8 SA_ClO4 - a8_ar1083 optic_hse_nbs2024 (split)': {'dir': '/root/sulfa-nlo-archive/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs2024',
                                                       'lin': {'11': ('optic_hse_nbs2024_shg123_lin11_0001_0001-linopt.out',
                                                                      '8187f3eed86bbabbc504295fce1b7de9'),
                                                               '12': ('optic_hse_nbs2024_shg213_lin12_0001_0002-linopt.out',
                                                                      '99a7c3aabd9c3d2c157dffb2ddbf548e'),
                                                               '13': ('optic_hse_nbs2024_shg233_lin13_0001_0003-linopt.out',
                                                                      'b4edbbe775dc39ce23674298af1a8e57'),
                                                               '22': ('optic_hse_nbs2024_shg112_lin22_0002_0002-linopt.out',
                                                                      'b1e2eb972f17f2c290781c2d617c871a'),
                                                               '23': ('optic_hse_nbs2024_shg222_lin23_0002_0003-linopt.out',
                                                                      '42750d789b65e137b7ec16ea690f952d'),
                                                               '33': ('optic_hse_nbs2024_shg211_lin33_0003_0003-linopt.out',
                                                                      '08c3de2495bf0f62e3fea4b7f5c4ce30')},
                                                       'shg': {'112': ('optic_hse_nbs2024_shg112_lin22_0001_0001_0002-ChiTotRe.out',
                                                                       'e327154bf31ef8d5a0197691069c155c',
                                                                       '30a659fe8ae8d47041d33b3ee00dbaf1'),
                                                               '123': ('optic_hse_nbs2024_shg123_lin11_0001_0002_0003-ChiTotRe.out',
                                                                       '17228be259105f54b3a695e7206b3b76',
                                                                       'd89942a3da6b5ace7cd8dcadc1f9d777'),
                                                               '211': ('optic_hse_nbs2024_shg211_lin33_0002_0001_0001-ChiTotRe.out',
                                                                       '139beef40821519de59b654a4a507546',
                                                                       'eca569a1d7a6637bffb2b473f10e11b7'),
                                                               '213': ('optic_hse_nbs2024_shg213_lin12_0002_0001_0003-ChiTotRe.out',
                                                                       '815846a7b3246c44ccdbd8cde8e79cb2',
                                                                       '69943aa3e6ab5514a1f5ad66e7fcafac'),
                                                               '222': ('optic_hse_nbs2024_shg222_lin23_0002_0002_0002-ChiTotRe.out',
                                                                       'df4595fc2766d5ddab0a853cd1428f41',
                                                                       '94f57d50cb955aee8e109543f631058e'),
                                                               '233': ('optic_hse_nbs2024_shg233_lin13_0002_0003_0003-ChiTotRe.out',
                                                                       '3a186be99d69f6b94b652c1a1473fb5b',
                                                                       '6f09aebcf2ba759167bc32cbb521bd42'),
                                                               '312': ('optic_hse_nbs2024_shg312_0003_0001_0002-ChiTotRe.out',
                                                                       '5cb2ff35c04318c2d3f74136d035ccc2',
                                                                       'a1440371358ec27653112f249b80a5b1'),
                                                               '323': ('optic_hse_nbs2024_shg323_0003_0002_0003-ChiTotRe.out',
                                                                       'da1b067febbf538b0255e3dcf53b6604',
                                                                       '50b7d31b5dbc38831c520ed6bca8d4a2')}},
 'A.9 SA_Cl - v4 msi_reruns_ar1083 optic_hse': {'dir': '/root/sulfa-nlo-archive/msi/v4_reruns/SA_Cl/run/optic_hse',
                                                'lin': {'11': ('optic_hse_0001_0001-linopt.out', '31c363a1d2533144a5110cdf736733a2'),
                                                        '12': ('optic_hse_0001_0002-linopt.out', '1b730f648d31e90bb9dc80b0c2273046'),
                                                        '13': ('optic_hse_0001_0003-linopt.out', 'd65ef8439bd20aafdb88f009c7cb7a13'),
                                                        '22': ('optic_hse_0002_0002-linopt.out', 'f5bd5254e143bb3ef7cb70ca3af174b8'),
                                                        '23': ('optic_hse_0002_0003-linopt.out', 'eac940007f4a483c47ae8ca468c23ac1'),
                                                        '33': ('optic_hse_0003_0003-linopt.out', 'ca8e25239a41d5a4a4deb9bd5632a5aa')},
                                                'shg': {}}}

KEY = {
    'KDP_a_Fdd2': 'A.1 KDP_a_Fdd2 - production_ar1083 optic_hse',
    'KDP_b_ice': 'A.2 KDP_b_ice - production_ar1083 optic_hse (split)',
    'SA_NO3': 'A.4 SA_NO3 - production_ar1083 optic_hse',
    'SA_H2PO4': 'A.6 SA_H2PO4 - production_ar1083 optic_hse',
    'SA_ClO4': 'A.8 SA_ClO4 - a8_ar1083 optic_hse_nbs2024 (split)',
    'SA_Cl': 'A.9 SA_Cl - v4 msi_reruns_ar1083 optic_hse',
    'SA_SO4': 'A.10 SA_SO4 - v4 msi_reruns_ar1083 optic_hse',
}
# archived md5 list next to the files: (list file, prefix of the listed relative path)
LISTS = {
    'KDP_a_Fdd2': (f'{ARCH}/piserver/ar1083/KDP_a_Fdd2/production_ar1083/MD5SUMS', ''),
    'KDP_b_ice': (f'{ARCH}/piserver/ar1083/KDP_b_ice/production_ar1083/MD5SUMS', ''),
    'SA_NO3': (f'{ARCH}/skdt/s1/ar1083/SA_NO3/production_ar1083/MD5SUMS', ''),
    'SA_H2PO4': (f'{ARCH}/msi/ar1083/SA_H2PO4/production_ar1083/MD5SUMS', ''),
    'SA_ClO4': (f'{ARCH}/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/MD5SUMS.w1', 'optic_hse_nbs2024/'),
    'SA_Cl': (f'{ARCH}/msi/v4_reruns/SA_Cl/MD5SUMS', 'run/optic_hse/'),
    'SA_SO4': (f'{ARCH}/msi/v4_reruns/SA_SO4/MD5SUMS', 'run/optic_hse/'),
}
CLO4_1518_DIR = f'{ARCH}/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/optic_hse_nbs1518'
CLO4_1518_LIST = f'{ARCH}/skdt/s4/runs/conv/nb22/SA_ClO4/a8/runs/MD5SUMS.w2'
CLO4_ROOT = {'112': 'shg112_lin22', '123': 'shg123_lin11', '211': 'shg211_lin33', '213': 'shg213_lin12',
             '222': 'shg222_lin23', '233': 'shg233_lin13', '312': 'shg312', '323': 'shg323'}


def _blocks(path):
    """Numeric blocks of a linopt file, in order (Im eps, Re eps, |eps|, kappa, n, R, alpha)."""
    blocks, cur = [], []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith('#'):
                if cur:
                    blocks.append(np.array(cur))
                    cur = []
                continue
            cur.append([float(x) for x in s.split()])
    if cur:
        blocks.append(np.array(cur))
    return blocks


def linopt(system, ij):
    """(E eV, Re eps_ij, Im eps_ij) of the run of record; md5 checked twice."""
    d = A5_APPENDIX[KEY[system]]
    fname, md5 = d['lin'][ij]
    lst, pre = LISTS[system]
    path = checked(os.path.join(d['dir'], fname), md5, lst, pre + fname, role=f'{system} linopt {ij}')
    b = _blocks(path)
    if len(b) != 7 or any(len(x) != 1332 for x in b):
        raise SystemExit(f'{path}: unexpected layout {[len(x) for x in b]}')
    e_im, im = b[0][:, 0], b[0][:, 1]
    e_re, re_ = b[1][:, 0], b[1][:, 1]
    assert np.array_equal(e_im, e_re)
    return e_re, re_, im


def _chitot(path):
    a = np.loadtxt(path, comments='#')
    if a.shape != (1332, 3):
        raise SystemExit(f'{path}: shape {a.shape}')
    return a[:, 0], a[:, 2]


def shg_d(system, ijk):
    """(E of the fundamental eV, complex d_ijk pm/V = 0.25 x (Re col3 + i Im col3)) of the run of record."""
    d = A5_APPENDIX[KEY[system]]
    fre, mre, mim = d['shg'][ijk]
    fim = fre.replace('ChiTotRe', 'ChiTotIm')
    lst, pre = LISTS[system]
    pre_ = checked(os.path.join(d['dir'], fre), mre, lst, pre + fre, role=f'{system} ChiTotRe {ijk}')
    pim_ = checked(os.path.join(d['dir'], fim), mim, lst, pre + fim, role=f'{system} ChiTotIm {ijk}')
    e1, r3 = _chitot(pre_)
    e2, i3 = _chitot(pim_)
    assert np.array_equal(e1, e2)
    return e1, 0.25 * (r3 + 1j * i3)


def clo4_nbs1518_d(ijk):
    """SA_ClO4 A8 band-trend run nband_sum 1518 (rows L331, L677, L678); md5 from MD5SUMS.w2 (read twice)."""
    from figcommon import _list_md5
    root = CLO4_ROOT[ijk]
    comp = '_'.join('%04d' % int(c) for c in ijk)
    out = []
    for kind in ('ChiTotRe', 'ChiTotIm'):
        fn = f'optic_hse_nbs1518_{root}_{comp}-{kind}.out'
        rel = 'optic_hse_nbs1518/' + fn
        expect = _list_md5(CLO4_1518_LIST, rel)
        if expect is None:
            raise SystemExit(f'{rel} not in {CLO4_1518_LIST}')
        out.append(_chitot(checked(os.path.join(CLO4_1518_DIR, fn), expect, CLO4_1518_LIST, rel,
                                   role=f'SA_ClO4 nbs1518 {kind} {ijk}')))
    assert np.array_equal(out[0][0], out[1][0])
    return out[0][0], 0.25 * (out[0][1] + 1j * out[1][1])


def principal_n(system):
    """E (eV), principal n (N x 3, ascending) from the symmetric 3x3 Re eps(omega); also max Im eps_ii."""
    comps = ['11', '12', '13', '22', '23', '33']
    data = {c: linopt(system, c) for c in comps}
    e = data['11'][0]
    for c in comps:
        assert np.array_equal(e, data[c][0])
    m = np.zeros((len(e), 3, 3))
    im = np.zeros((len(e), 3, 3))
    idx = {'11': (0, 0), '12': (0, 1), '13': (0, 2), '22': (1, 1), '23': (1, 2), '33': (2, 2)}
    for c, (i, j) in idx.items():
        m[:, i, j] = m[:, j, i] = data[c][1]
        im[:, i, j] = im[:, j, i] = data[c][2]
    lam = np.linalg.eigvalsh(m)
    return e, np.sqrt(lam), m, im
