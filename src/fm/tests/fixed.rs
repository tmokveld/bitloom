//! Two small files, made by a program that was written from the description of the format alone
//! and sorts the suffixes itself. Each is its records, then the words that are not zero with
//! their offsets.

type Records = [(usize, &'static str)];
type Words = [(usize, u64)];

pub(super) const SOME: (&Records, usize, &Words) = (
    &[
        (
            1,
            "NNTGctCAtaTTttgGTGgACGAaAatgggtGcCAGtTagaggcgTcAaGcCTaaCCttCcCgGAaggCA\
            AgNcaTAaACCATgaaGAcccGggtgCagTagaacAgcAgGActccatAAAcatacGcGccaagCAGaTa\
            TcGgCCccTtGCcTtaTCATcGaNNNN",
        ),
        (2, "NNN"),
        (
            4,
            "cCcGgaatcgaggAgGTAtgTAtacTCaCTAATgAAtCGaTAgACcGatAcTTCCGTaGANNNNNNNTGc\
            tCAtaTTttgGTGgACGAaAatgggtGcCAGtTagaggcgTcAaGcCTaaCCttCcCgGAaggCAAgtgA\
            aTagAtcAAGACACtAC",
        ),
        (
            9,
            "-tcGcCcggacaTcgCGAgCGActgAgActcggtATTaCgTgGAccaCtCgCcCAtGTgACCgGAcCACt\
            aaCATCCAcGCTGTtgacgcgCgTgGgtGgGGCtttGGaTGcTagaTaAatgTGcTctGgtTtAtCgAtT\
            TCTaTTaGGAaGAcGgCCCCaaActcAAccggtCTtgGcCaCgCtaCcctaaCcCtcAaGGN",
        ),
    ],
    896,
    &[
        // Envelope.
        (0, 0x6d_6f6f_6c74_6962),
        (8, 0x2_0000_0001),
        (16, 0x80_0000_0001),
        (24, 0x380),
        (32, 0x5),
        // Rows, runs, places, end, records, checksum.
        (64, 0x203),
        (72, 0x5),
        (80, 0xe),
        (88, 0x209),
        (96, 0x3),
        (120, 0x4a22_4720_712f_cc59),
        // Metadata and checksum.
        (128, 0x73_656d_616e),
        (184, 0x42bb_fb33_1c08_cf79),
        // First places of the records.
        (192, 0xa3_0000_0000),
        (200, 0x140),
        // Their numbers.
        (256, 0x1),
        (264, 0x4),
        (272, 0x9),
        // Rows of the runs.
        (320, 0xbe_0000_00a4),
        (328, 0x1d9_0000_01c7),
        (336, 0x1da),
        // Their places.
        (384, 0xa3_0000_0049),
        (392, 0x2_0000_0141),
        (400, 0xe6),
        // Line 0.
        (448, 0x8d_0000_0005),
        (456, 0x195_0000_0112),
        (464, 0xa010_0444_f37a_4e08),
        (472, 0xe761_bd03_0be4_d2bd),
        (480, 0x31a1_3ace_17be_db61),
        (488, 0x78db_8c7b_0c6a_c7e3),
        (496, 0xa197_40e5_42f4_dd86),
        (504, 0xbe39_c2c1_a47b_9f24),
        // Line 1.
        (512, 0xbb_0000_0033),
        (520, 0x1c1_0000_0148),
        (528, 0x4383_ef83_bc31_35e8),
        (536, 0x8461_e240_a2d1_ba01),
        (544, 0x6c6f_8727_f8fe_749d),
        (552, 0x702c_a013_f722_d000),
        (560, 0x9a08_4bce_fe07_068c),
        (568, 0x3f8e_e127_0179_846e),
        // Line 2.
        (576, 0xf2_0000_0069),
        (584, 0x1e8_0000_0174),
        (592, 0xcf12_35c1_7f09_1899),
        (600, 0xcfbf_08e1_808c_1c43),
        (608, 0x1),
        (616, 0x80c1_bcd9_0018_efa7),
        (624, 0x9d62_6073_f8f6_a803),
        (632, 0x1),
        // Marks 0.
        (640, 0x800_0000_0000),
        (648, 0x1_0001),
        (664, 0x20_0044_0008_0001),
        (680, 0x1_0000_0000),
        (688, 0x1000_8004_2200_0000),
        // Marks 1.
        (704, 0xe),
        // Places.
        (768, 0x40_0000_01e0),
        (776, 0x60_0000_0180),
        (784, 0x200_0000_0020),
        (792, 0xa0_0000_0120),
        (800, 0x100_0000_0080),
        (808, 0x160_0000_01c0),
        (816, 0xc0_0000_01a0),
        // Checksum.
        (888, 0xd1d6_91f9_6b91_8e99),
    ],
);

pub(super) const NONE: (&Records, usize, &Words) = (
    &[(0, "NN"), (1, "")],
    384,
    &[
        // Envelope.
        (0, 0x6d_6f6f_6c74_6962),
        (8, 0x2_0000_0001),
        (16, 0x80_0000_0001),
        (24, 0x180),
        (32, 0x5),
        // Rows, runs, places, end, records, checksum.
        (64, 0x1),
        (120, 0xbcb2_7f5a_86c7_a9dd),
        // Metadata and checksum.
        (128, 0x73_656d_616e),
        (184, 0x74a4_7824_7ae0_7dce),
        // Line 0.
        (192, 0x1_0000_0001),
        (200, 0x1_0000_0001),
        // Marks 0.
        // Checksum.
        (376, 0xc3d7_2a7e_edd7_7ae4),
    ],
);
