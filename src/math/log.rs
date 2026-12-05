//! ln, log2 and log10, and the double-double logarithms other functions use
//! (`ln_dd`, `ln_of_dd`, `ln_sum_with_sqrt_corr`).
//!
//! x = 2^k z, z near a table point c (128 entries), r = z/c - 1:
//! ln x = k ln2 + ln c + log1p(r) with a polynomial for log1p, in
//! double-double; near 1 a direct polynomial in x - 1 (`ln1p_near1`, which
//! log1p also uses). log2 and log10 use the same reduction with their own
//! tables (`log2_or_log10`).
//!
//! Where |ln x| is small (near 1, and |k| <= 1), the terms that would cost
//! up to 0.02-0.06 ULP before the final rounding (r's own rounding, r^2/2
//! and r^3/3 near 1) are carried exactly or in double-double: the error
//! before rounding stays below about 0.006 ULP, which the directed rounding
//! modes add to their full ULP.

use super::{LN2_HI, LN2_LO, f64_from_bits, f64_to_bits, fasttwosum};

// ========= glibc-derived log tables (N=128) =========

const LOG_TABLE_BITS: u32 = 7;
const N: u64 = 1u64 << LOG_TABLE_BITS;
const OFF: u64 = 0x3fe6000000000000;

const LOG_INVC_U64: [u64; 128] = [
    0x3ff734f0c3e0de9fu64,
    0x3ff713786a2ce91fu64,
    0x3ff6f26008fab5a0u64,
    0x3ff6d1a61f138c7du64,
    0x3ff6b1490bc5b4d1u64,
    0x3ff69147332f0cbau64,
    0x3ff6719f18224223u64,
    0x3ff6524f99a51ed9u64,
    0x3ff63356aa8f24c4u64,
    0x3ff614b36b9ddc14u64,
    0x3ff5f66452c65c4cu64,
    0x3ff5d867b5912c4fu64,
    0x3ff5babccb5b90deu64,
    0x3ff59d61f2d91a78u64,
    0x3ff5805612465687u64,
    0x3ff56397cee76bd3u64,
    0x3ff54725e2a77f93u64,
    0x3ff52aff42064583u64,
    0x3ff50f22dbb2bddfu64,
    0x3ff4f38f4734ded7u64,
    0x3ff4d843cfde2840u64,
    0x3ff4bd3ec078a3c8u64,
    0x3ff4a27fc3e0258au64,
    0x3ff4880524d48434u64,
    0x3ff46dce1b192d0bu64,
    0x3ff453d9d3391854u64,
    0x3ff43a2744b4845au64,
    0x3ff420b54115f8fbu64,
    0x3ff40782da3ef4b1u64,
    0x3ff3ee8f5d57fe8fu64,
    0x3ff3d5d9a00b4ce9u64,
    0x3ff3bd60c010c12bu64,
    0x3ff3a5242b75dab8u64,
    0x3ff38d22cd9fd002u64,
    0x3ff3755bc5847a1cu64,
    0x3ff35dce49ad36e2u64,
    0x3ff34679984dd440u64,
    0x3ff32f5cceffcb24u64,
    0x3ff3187775a10d49u64,
    0x3ff301c8373e3990u64,
    0x3ff2eb4ebb95f841u64,
    0x3ff2d50a0219a9d1u64,
    0x3ff2bef9a8b7fd2au64,
    0x3ff2a91c7a0c1babu64,
    0x3ff293726014b530u64,
    0x3ff27dfa5757a1f5u64,
    0x3ff268b39b1d3bbfu64,
    0x3ff2539d838ff5bdu64,
    0x3ff23eb7aac9083bu64,
    0x3ff22a012ba940b6u64,
    0x3ff2157996cc4132u64,
    0x3ff201201dd2fc9bu64,
    0x3ff1ecf4494d480bu64,
    0x3ff1d8f5528f6569u64,
    0x3ff1c52311577e7cu64,
    0x3ff1b17c74cb26e9u64,
    0x3ff19e010c2c1ab6u64,
    0x3ff18ab07bb670bdu64,
    0x3ff1778a25efbcb6u64,
    0x3ff1648d354c31dau64,
    0x3ff151b990275fddu64,
    0x3ff13f0ea432d24cu64,
    0x3ff12c8b7210f9dau64,
    0x3ff11a3028ecb531u64,
    0x3ff107fbda8434afu64,
    0x3ff0f5ee0f4e6bb3u64,
    0x3ff0e4065d2a9fceu64,
    0x3ff0d244632ca521u64,
    0x3ff0c0a77ce2981au64,
    0x3ff0af2f83c636d1u64,
    0x3ff09ddb98a01339u64,
    0x3ff08cabaf52e7dfu64,
    0x3ff07b9f2f4e28fbu64,
    0x3ff06ab58c358f19u64,
    0x3ff059eea5ecf92cu64,
    0x3ff04949cdd12c90u64,
    0x3ff038c6c6f0ada9u64,
    0x3ff02865137932a9u64,
    0x3ff0182427ea7348u64,
    0x3ff008040614b195u64,
    0x3fefe01ff726fa1au64,
    0x3fefa11cc261ea74u64,
    0x3fef6310b081992eu64,
    0x3fef25f63ceeadcdu64,
    0x3feee9c8039113e7u64,
    0x3feeae8078cbb1abu64,
    0x3fee741aa29d0c9bu64,
    0x3fee3a91830a99b5u64,
    0x3fee01e009609a56u64,
    0x3fedca01e577bb98u64,
    0x3fed92f20b7c9103u64,
    0x3fed5cac66fb5cceu64,
    0x3fed272caa5ede9du64,
    0x3fecf26e3e6b2ccdu64,
    0x3fecbe6da2a77902u64,
    0x3fec8b266d37086du64,
    0x3fec5894bd5d5804u64,
    0x3fec26b533bb9f8cu64,
    0x3febf583eeece73fu64,
    0x3febc4fd75db96c1u64,
    0x3feb951e0c864a28u64,
    0x3feb65e2c5ef3e2cu64,
    0x3feb374867c9888bu64,
    0x3feb094b211d304au64,
    0x3feadbe885f2ef7eu64,
    0x3feaaf1d31603da2u64,
    0x3fea82e63fd358a7u64,
    0x3fea5740ef09738bu64,
    0x3fea2c2a90ab4b27u64,
    0x3fea01a01393f2d1u64,
    0x3fe9d79f24db3c1bu64,
    0x3fe9ae2505c7b190u64,
    0x3fe9852ef297ce2fu64,
    0x3fe95cbaeea44b75u64,
    0x3fe934c69de74838u64,
    0x3fe90d4f2f6752e6u64,
    0x3fe8e6528effd79du64,
    0x3fe8bfce9fcc007cu64,
    0x3fe899c0dabec30eu64,
    0x3fe87427aa2317fbu64,
    0x3fe84f00acb39a08u64,
    0x3fe82a49e8653e55u64,
    0x3fe8060195f40260u64,
    0x3fe7e22563e0a329u64,
    0x3fe7beb377dcb5adu64,
    0x3fe79baa679725c2u64,
    0x3fe77907f2170657u64,
    0x3fe756cadbd6130cu64,
];

const LOG_LOGC_U64: [u64; 128] = [
    0xbfd7cc7f79e69000u64,
    0xbfd76feec20d0000u64,
    0xbfd713e31351e000u64,
    0xbfd6b85b38287800u64,
    0xbfd65d5590807800u64,
    0xbfd602d076180000u64,
    0xbfd5a8ca86909000u64,
    0xbfd54f4356035000u64,
    0xbfd4f637c36b4000u64,
    0xbfd49da7fda85000u64,
    0xbfd445923989a800u64,
    0xbfd3edf439b0b800u64,
    0xbfd396ce448f7000u64,
    0xbfd3401e17bda000u64,
    0xbfd2e9e2ef468000u64,
    0xbfd2941b3830e000u64,
    0xbfd23ec58cda8800u64,
    0xbfd1e9e129279000u64,
    0xbfd1956d2b48f800u64,
    0xbfd141679ab9f800u64,
    0xbfd0edd094ef9800u64,
    0xbfd09aa518db1000u64,
    0xbfd047e65263b800u64,
    0xbfcfeb224586f000u64,
    0xbfcf474a7517b000u64,
    0xbfcea4443d103000u64,
    0xbfce020d44e9b000u64,
    0xbfcd60a22977f000u64,
    0xbfccc00104959000u64,
    0xbfcc202956891000u64,
    0xbfcb81178d811000u64,
    0xbfcae2c9ccd3d000u64,
    0xbfca45402e129000u64,
    0xbfc9a877681df000u64,
    0xbfc90c6d69483000u64,
    0xbfc87120a645c000u64,
    0xbfc7d68fb4143000u64,
    0xbfc73cb83c627000u64,
    0xbfc6a39a9b376000u64,
    0xbfc60b3154b7a000u64,
    0xbfc5737d76243000u64,
    0xbfc4dc7b8fc23000u64,
    0xbfc4462c51d20000u64,
    0xbfc3b08abc830000u64,
    0xbfc31b996b490000u64,
    0xbfc2875490a44000u64,
    0xbfc1f3b9f879a000u64,
    0xbfc160c8252ca000u64,
    0xbfc0ce7f57f72000u64,
    0xbfc03cdc49fea000u64,
    0xbfbf57bdbc4b8000u64,
    0xbfbe370896404000u64,
    0xbfbd17983ef94000u64,
    0xbfbbf9674ed8a000u64,
    0xbfbadc79202f6000u64,
    0xbfb9c0c3e7288000u64,
    0xbfb8a646b372c000u64,
    0xbfb78d01b3ac0000u64,
    0xbfb674f145380000u64,
    0xbfb55e0e6d878000u64,
    0xbfb4485cdea1e000u64,
    0xbfb333d94d6aa000u64,
    0xbfb22079f8c56000u64,
    0xbfb10e4698622000u64,
    0xbfaffa6c6ad20000u64,
    0xbfadda8d4a774000u64,
    0xbfabbcece4850000u64,
    0xbfa9a1894012c000u64,
    0xbfa788583302c000u64,
    0xbfa5715e67d68000u64,
    0xbfa35c8a49658000u64,
    0xbfa149e364154000u64,
    0xbf9e72c082eb8000u64,
    0xbf9a55f152528000u64,
    0xbf963d62cf818000u64,
    0xbf9228fb8caa0000u64,
    0xbf8c317b20f90000u64,
    0xbf8419355daa0000u64,
    0xbf781203c2ec0000u64,
    0xbf60040979240000u64,
    0x3f6feff384900000u64,
    0x3f87dc41353d0000u64,
    0x3f93cea3c4c28000u64,
    0x3f9b9fc114890000u64,
    0x3fa1b0d8ce110000u64,
    0x3fa58a5bd001c000u64,
    0x3fa95c8340d88000u64,
    0x3fad276aef578000u64,
    0x3fb07598e598c000u64,
    0x3fb253f5e30d2000u64,
    0x3fb42edd8b380000u64,
    0x3fb606598757c000u64,
    0x3fb7da76356a0000u64,
    0x3fb9ab434e1c6000u64,
    0x3fbb78c7bb0d6000u64,
    0x3fbd431332e72000u64,
    0x3fbf0a3171de6000u64,
    0x3fc067152b914000u64,
    0x3fc147858292b000u64,
    0x3fc2266ecdca3000u64,
    0x3fc303d7a6c55000u64,
    0x3fc3dfc33c331000u64,
    0x3fc4ba366b7a8000u64,
    0x3fc5933928d1f000u64,
    0x3fc66acd2418f000u64,
    0x3fc740f8ec669000u64,
    0x3fc815c0f51af000u64,
    0x3fc8e92954f68000u64,
    0x3fc9bb3602f84000u64,
    0x3fca8bed1c2c0000u64,
    0x3fcb5b515c01d000u64,
    0x3fcc2967ccbcc000u64,
    0x3fccf635d5486000u64,
    0x3fcdc1bd3446c000u64,
    0x3fce8c01b8cfe000u64,
    0x3fcf5509c0179000u64,
    0x3fd00e6c121fb800u64,
    0x3fd071b80e93d000u64,
    0x3fd0d46b9e867000u64,
    0x3fd13687334bd000u64,
    0x3fd1980d67234800u64,
    0x3fd1f8ffe0cc8000u64,
    0x3fd2595fd7636800u64,
    0x3fd2b9300914a800u64,
    0x3fd3187210436000u64,
    0x3fd377266dec1800u64,
    0x3fd3d54ffbaf3000u64,
    0x3fd432eee32fe000u64,
];

const LOG_CHI_U64: [u64; 128] = [
    0x3fe61000014fb66bu64,
    0x3fe63000034db495u64,
    0x3fe650000d94d478u64,
    0x3fe67000074e6fadu64,
    0x3fe68ffffedf0faeu64,
    0x3fe6b0000763c5bcu64,
    0x3fe6d0001e5cc1f6u64,
    0x3fe6efffeb05f63eu64,
    0x3fe710000e869780u64,
    0x3fe72ffffc67e912u64,
    0x3fe74fffdf81116au64,
    0x3fe770000f679c90u64,
    0x3fe78ffffa7ec835u64,
    0x3fe7affffe20c2e6u64,
    0x3fe7cfffed3fc900u64,
    0x3fe7efffe9261a76u64,
    0x3fe81000049ca3e8u64,
    0x3fe8300017932c8fu64,
    0x3fe850000633739cu64,
    0x3fe87000204289c6u64,
    0x3fe88fffebf57904u64,
    0x3fe8b00022bc04dfu64,
    0x3fe8cfffe50c1b8au64,
    0x3fe8effffc918e43u64,
    0x3fe910001efa5fc7u64,
    0x3fe9300013467bb9u64,
    0x3fe94fffe6ee076fu64,
    0x3fe96fffde3c12d1u64,
    0x3fe98ffff4458a0du64,
    0x3fe9afffdd982e3eu64,
    0x3fe9cfffed49fb66u64,
    0x3fe9f00020f19c51u64,
    0x3fea10001145b006u64,
    0x3fea300007bbf6fau64,
    0x3fea500010971d79u64,
    0x3fea70001df52e48u64,
    0x3fea90001c593352u64,
    0x3feab0002a4f3e4bu64,
    0x3feacfffd7ae1ed1u64,
    0x3feaefffee510478u64,
    0x3feb0fffdb650d5bu64,
    0x3feb2ffffeaaca57u64,
    0x3feb4fffd995badcu64,
    0x3feb7000249e659cu64,
    0x3feb8ffff9871640u64,
    0x3febafffd204cb4fu64,
    0x3febcfffd2415c45u64,
    0x3febeffff86309dfu64,
    0x3fec0fffe1b57653u64,
    0x3fec2ffff1fa57e3u64,
    0x3fec4fffdcbfe424u64,
    0x3fec6fffed54b9f7u64,
    0x3fec8fffeb998fd5u64,
    0x3fecb0002125219au64,
    0x3feccfffdd94469cu64,
    0x3fecefffeafdc476u64,
    0x3fed1000169af82bu64,
    0x3fed30000d0ff71du64,
    0x3fed4fffea790fc4u64,
    0x3fed70002edc87e5u64,
    0x3fed900021dc82aau64,
    0x3fedafffd86b0283u64,
    0x3fedd000296c4739u64,
    0x3fedefffe54490f5u64,
    0x3fee0fffcdabf694u64,
    0x3fee2fffdb52c8ddu64,
    0x3fee4ffff24216efu64,
    0x3fee6fffe88a5e11u64,
    0x3fee9000119eff0du64,
    0x3feeafffdfa51744u64,
    0x3feed0001a127fa1u64,
    0x3feef00007babcc4u64,
    0x3fef0ffff57a8d02u64,
    0x3fef30001ee58ac7u64,
    0x3fef4ffff5823494u64,
    0x3fef6ffffca94c6bu64,
    0x3fef8fffe1f9c441u64,
    0x3fefafffd2e0e37eu64,
    0x3fefd0001c77e49eu64,
    0x3fefeffff7e0c331u64,
    0x3ff00ffff465606eu64,
    0x3ff02ffff3867a58u64,
    0x3ff04ffffdfc0d17u64,
    0x3ff0700003cd4d82u64,
    0x3ff08ffff9f2cbe8u64,
    0x3ff0b000010cda65u64,
    0x3ff0d00001a4d338u64,
    0x3ff0effffadafdfdu64,
    0x3ff110000bbafd96u64,
    0x3ff12ffffae5f45du64,
    0x3ff150000dd59ad9u64,
    0x3ff170000f21559au64,
    0x3ff18ffffc275426u64,
    0x3ff1b000123d3c59u64,
    0x3ff1cffff8299eb7u64,
    0x3ff1effff48ad400u64,
    0x3ff210000c8b86a4u64,
    0x3ff2300003854303u64,
    0x3ff24fffffbcf684u64,
    0x3ff26ffff52921d9u64,
    0x3ff2900014933a3cu64,
    0x3ff2b00014556313u64,
    0x3ff2cfffebfe523bu64,
    0x3ff2f0000bb8ad96u64,
    0x3ff30ffffb7ae2afu64,
    0x3ff32ffffeac5f7fu64,
    0x3ff350000ca66756u64,
    0x3ff3700011fbf721u64,
    0x3ff38ffff9592fb9u64,
    0x3ff3b00004ddd242u64,
    0x3ff3cffff5b2c957u64,
    0x3ff3efffeab0b418u64,
    0x3ff410001532aff4u64,
    0x3ff4300017478b29u64,
    0x3ff44fffe795b463u64,
    0x3ff46fffe80475e0u64,
    0x3ff48fffef6fc1e7u64,
    0x3ff4afffe5bea704u64,
    0x3ff4d000171027deu64,
    0x3ff4f0000ff03ee2u64,
    0x3ff5100012dc4bd1u64,
    0x3ff530001605277au64,
    0x3ff54fffecdb704cu64,
    0x3ff56fffef5f54a9u64,
    0x3ff5900017e61012u64,
    0x3ff5b00003c93e92u64,
    0x3ff5d0001d4919bcu64,
    0x3ff5efffe7b87a89u64,
];

const LOG_CLO_U64: [u64; 128] = [
    0x3c7e026c91425b3cu64,
    0x3c8dbfea48005d41u64,
    0x3c8e7fa786d6a5b7u64,
    0x3c61fcea6b54254cu64,
    0xbc7c7e274c590efdu64,
    0xbc8ac16848dcda01u64,
    0x3c833f1c9d499311u64,
    0xbc7e80041ae22d53u64,
    0x3c7bff6671097952u64,
    0x3c8c00e226bd8724u64,
    0xbc6e02916ef101d2u64,
    0xbc67fc71cd549c74u64,
    0x3c81bec19ef50483u64,
    0xbc707e1729cc6465u64,
    0xbc808072087b8b1cu64,
    0x3c8dc0286d9df9aeu64,
    0x3c897fd251e54c33u64,
    0xbc8afee9b630f381u64,
    0x3c89bfbf6b6535bcu64,
    0xbc8bbf65f3117b75u64,
    0xbc89006ea23dcb57u64,
    0xbc7d00df38e04b0au64,
    0xbc88007146ff9f05u64,
    0x3c83817bd07a7038u64,
    0x3c893e9176dfb403u64,
    0x3c7f804e4b980276u64,
    0xbc8f7ef0d9ff622eu64,
    0xbc7082aa962638bau64,
    0xbc87801b9164a8efu64,
    0xbc8740e08a5a9337u64,
    0x3c3fce08c19be000u64,
    0xbc8a3faa27885b0au64,
    0x3c74ff489958da56u64,
    0x3c8cbeab8a2b6d18u64,
    0x3c88fecadd787930u64,
    0xbc8f41763dd8abdbu64,
    0xbc8ebf0284c27612u64,
    0xbc69fd043cff3f5fu64,
    0xbc823ee7129070b4u64,
    0x3c6a063ee00edea3u64,
    0x3c5a06c8381f0ab9u64,
    0xbc79011e74233c1du64,
    0xbc79ff1068862a9fu64,
    0x3c8aff45d0864f3eu64,
    0x3c7cfe7796c2c3f9u64,
    0xbc63ff27eef22bc4u64,
    0xbc6cffb7ee3bea21u64,
    0xbc814103972e0b5cu64,
    0x3c8bc16494b76a19u64,
    0xbc64feef8d30c6edu64,
    0xbc843f68bcec4775u64,
    0x3c847ea3f053e0ecu64,
    0x3c7383068df992f1u64,
    0xbc68fd8e64180e04u64,
    0x3c8e7ebe1cc7ea72u64,
    0x3c8ebe39ad9f88feu64,
    0x3c757d91a8b95a71u64,
    0x3c89c1906970c7dau64,
    0xbc580e37c558fe0cu64,
    0xbc7f80d64dc10f44u64,
    0xbc747c8f94fd5c5cu64,
    0x3c8c7f1dc521617eu64,
    0x3c88019eb2ffb153u64,
    0x3c6e00d2c652cc89u64,
    0xbc7f8340202d69d2u64,
    0x3c7b00c1ca1b0864u64,
    0x3c72ffa8b094ab51u64,
    0xbc57f673b1efbe59u64,
    0xbc84808d5e0bc801u64,
    0x3c780006d54320b5u64,
    0xbc5002f860565c92u64,
    0xbc8540445d35e611u64,
    0xbc4ffb3139ef9105u64,
    0x3c8a81acf2731155u64,
    0x3c8a3f41d4d7c743u64,
    0xbc6202f41c987875u64,
    0x3c777dd1f477e74bu64,
    0xbc6f01199a7ca331u64,
    0x3c7181ee4bceacb1u64,
    0xbc6e05370170875au64,
    0xbc8a7ead491c0adau64,
    0xbc977f69c3fcb2e0u64,
    0x3c97bffe34cb945bu64,
    0x3c820083c0e456cbu64,
    0xbc6dffdfbe37751au64,
    0xbc913f7faee626ebu64,
    0x3c807dfa79489ff7u64,
    0xbc77040570d66bc0u64,
    0x3c8e80d4846d0b62u64,
    0x3c9dbffa64fd36efu64,
    0x3c9a0077701250aeu64,
    0x3c8dfdf9e2e3deeeu64,
    0x3c910030dc3b7273u64,
    0x3c997f7980030188u64,
    0xbc65f932ab9f8c67u64,
    0x3c937fbf9da75bebu64,
    0x3c9f806b91fd5b22u64,
    0x3c93ffc2eb9fbf33u64,
    0x3c7601e77e2e2e72u64,
    0x3c7ffcbb767f0c61u64,
    0xbc7202ca3c02412bu64,
    0xbc92808233f21f02u64,
    0xbc88ff7e384fdcf2u64,
    0xbc85ff51503041c5u64,
    0xbc810071885e289du64,
    0xbc91ff5d3fb7b715u64,
    0x3c957f82228b82bdu64,
    0x3c8000bac40dd5ccu64,
    0xbc943f9d2db2a751u64,
    0x3c857f6b707638e1u64,
    0x3c7a023a10bf1231u64,
    0x3c987f6d66b152b0u64,
    0x3c67f8375f198524u64,
    0x3c8301e672dc5143u64,
    0x3c89ff69b8b2895au64,
    0xbc95c0b19bc2f254u64,
    0x3c9b4009f23a2a72u64,
    0xbc94ffb7bf0d7d45u64,
    0xbc99c06471dc6a3du64,
    0x3c977f890b85531cu64,
    0x3c6004657166a436u64,
    0xbc96bfcece233209u64,
    0xbc8902720505a1d7u64,
    0x3c9bbfe60ec96412u64,
    0x3c887ec581afef90u64,
    0xbc9f41080abf0cc0u64,
    0xbc98812afb254729u64,
    0xbc947eb780ed6904u64,
];

// ========= ln(x) =========

const LOG_A0: f64 = f64::from_bits(0xbfe0000000000001);
const LOG_A1: f64 = f64::from_bits(0x3fd555555551305b);
const LOG_A2: f64 = f64::from_bits(0xbfcfffffffeb4590);
const LOG_A3: f64 = f64::from_bits(0x3fc999b324f10111);
const LOG_A4: f64 = f64::from_bits(0xbfc55575e506c89f);

const LOG_B1: f64 = f64::from_bits(0x3fd5555555555577);
const LOG_B2: f64 = f64::from_bits(0xbfcffffffffffdcb);
const LOG_B3: f64 = f64::from_bits(0x3fc999999995dd0c);
const LOG_B4: f64 = f64::from_bits(0xbfc55555556745a7);
const LOG_B5: f64 = f64::from_bits(0x3fc24924a344de30);
const LOG_B6: f64 = f64::from_bits(0xbfbfffffa4423d65);
const LOG_B7: f64 = f64::from_bits(0x3fbc7184282ad6ca);
const LOG_B8: f64 = f64::from_bits(0xbfb999eb43b068ff);
const LOG_B9: f64 = f64::from_bits(0x3fb78182f7afd085);
const LOG_B10: f64 = f64::from_bits(0xbfb5521375d145cd);

/// ln's near-1 window, [1 - 2^-4, 1 + 0x1.09p-4): handled by a polynomial in
/// x - 1 rather than the table reduction.
const NEAR1_LO: u64 = 0x3fee000000000000;
const NEAR1_HI: u64 = 0x3ff1090000000000;

/// -log2(invc[i]) as (hi, lo): with r = z invc - 1, log2(z) = this + log2(1 + r).
const LOG2_C: [(f64, f64); 128] = [
    (
        f64::from_bits(0xbfe12aceec3e5bd6),
        f64::from_bits(0x3c733a00ab6fb8c7),
    ),
    (
        f64::from_bits(0xbfe0e8095a9b9703),
        f64::from_bits(0x3c4a6797fde48505),
    ),
    (
        f64::from_bits(0xbfe0a5a3bffd7f7f),
        f64::from_bits(0x3c78acf9612bd69a),
    ),
    (
        f64::from_bits(0xbfe0639d3d191a0e),
        f64::from_bits(0x3c8200522b235735),
    ),
    (
        f64::from_bits(0xbfe021f4a5ce0234),
        f64::from_bits(0x3c89502330e883f8),
    ),
    (
        f64::from_bits(0xbfdfc15193082b39),
        f64::from_bits(0x3c781c1ae2005073),
    ),
    (
        f64::from_bits(0xbfdf3f7151378744),
        f64::from_bits(0x3c787ccb90df0885),
    ),
    (
        f64::from_bits(0xbfdebe47ea7ec192),
        f64::from_bits(0xbc477886d7867252),
    ),
    (
        f64::from_bits(0xbfde3dd0db3d5d45),
        f64::from_bits(0x3c6c9e50eb2f999d),
    ),
    (
        f64::from_bits(0xbfddbe0c67139a71),
        f64::from_bits(0x3c52da8324a164d9),
    ),
    (
        f64::from_bits(0xbfdd3ef7f788917b),
        f64::from_bits(0x3c712a1851ba00d8),
    ),
    (
        f64::from_bits(0xbfdcc0905169c8c8),
        f64::from_bits(0xbc562942335abd07),
    ),
    (
        f64::from_bits(0xbfdc42d5da58b93b),
        f64::from_bits(0xbc35969f3e42f9ac),
    ),
    (
        f64::from_bits(0xbfdbc5c54fde601d),
        f64::from_bits(0x3c614a7af55d2d20),
    ),
    (
        f64::from_bits(0xbfdb495d97464242),
        f64::from_bits(0x3c63b045c0d1750f),
    ),
    (
        f64::from_bits(0xbfdacd9c6b323d75),
        f64::from_bits(0xbc628fe4fe417593),
    ),
    (
        f64::from_bits(0xbfda527fc7ad8078),
        f64::from_bits(0xbc4bc2a6ba09ad18),
    ),
    (
        f64::from_bits(0xbfd9d80691cb1e16),
        f64::from_bits(0xbc6bf127c1974080),
    ),
    (
        f64::from_bits(0xbfd95e2f83c53705),
        f64::from_bits(0xbc7097de02b344d1),
    ),
    (
        f64::from_bits(0xbfd8e4f7c5bdf23b),
        f64::from_bits(0xbc74e9ae00862151),
    ),
    (
        f64::from_bits(0xbfd86c5f8234b845),
        f64::from_bits(0x3c7f7c7971bba5e8),
    ),
    (
        f64::from_bits(0xbfd7f46263a57e8a),
        f64::from_bits(0x3c614f9a5457569a),
    ),
    (
        f64::from_bits(0xbfd77d021abbad6a),
        f64::from_bits(0x3c67fd9d3ec68dd6),
    ),
    (
        f64::from_bits(0xbfd7063a2714321b),
        f64::from_bits(0xbc50d62c970c1f14),
    ),
    (
        f64::from_bits(0xbfd6900a16169cb0),
        f64::from_bits(0x3c758608d9eb70b6),
    ),
    (
        f64::from_bits(0xbfd61a7136033e26),
        f64::from_bits(0xbc7ecd80276082ed),
    ),
    (
        f64::from_bits(0xbfd5a56dd5a9e83c),
        f64::from_bits(0x3c4e405c62224d7e),
    ),
    (
        f64::from_bits(0xbfd530fd83822926),
        f64::from_bits(0xbc6f115e11a85648),
    ),
    (
        f64::from_bits(0xbfd4bd1ee0dddeba),
        f64::from_bits(0xbc7ebdbd33ac5bc6),
    ),
    (
        f64::from_bits(0xbfd449d1919ac645),
        f64::from_bits(0xbc710ed2bd7a1d5b),
    ),
    (
        f64::from_bits(0xbfd3d713028aba8e),
        f64::from_bits(0x3c44f50773edf74f),
    ),
    (
        f64::from_bits(0xbfd364e1dbd6c2b3),
        f64::from_bits(0x3c530fa6ece1a155),
    ),
    (
        f64::from_bits(0xbfd2f33e2ff04511),
        f64::from_bits(0xbc716b843d1b8b66),
    ),
    (
        f64::from_bits(0xbfd28225a0196371),
        f64::from_bits(0xbc6001ab8f98ec7c),
    ),
    (
        f64::from_bits(0xbfd21196ae3d0408),
        f64::from_bits(0xbc7752b8ab8ed66b),
    ),
    (
        f64::from_bits(0xbfd1a1903d35fbcf),
        f64::from_bits(0xbc561451f75d0882),
    ),
    (
        f64::from_bits(0xbfd13211472926c3),
        f64::from_bits(0x3c72dcab642e3a71),
    ),
    (
        f64::from_bits(0xbfd0c3181c7e6549),
        f64::from_bits(0xbc6fe61d3f43777d),
    ),
    (
        f64::from_bits(0xbfd054a4ff97da38),
        f64::from_bits(0x3c545bcfab93f82b),
    ),
    (
        f64::from_bits(0xbfcfcd67f794a8e5),
        f64::from_bits(0xbc59cec4c8e0cf5d),
    ),
    (
        f64::from_bits(0xbfcef28ba69f2eba),
        f64::from_bits(0x3c6d351a01e82abe),
    ),
    (
        f64::from_bits(0xbfce18b01720a91f),
        f64::from_bits(0x3c30485d2a141e7d),
    ),
    (
        f64::from_bits(0xbfcd3fd64760090c),
        f64::from_bits(0x3c69a951d64f8788),
    ),
    (
        f64::from_bits(0xbfcc67f700fb57e3),
        f64::from_bits(0xbc5e263617cd9e83),
    ),
    (
        f64::from_bits(0xbfcb911606e0baf5),
        f64::from_bits(0xbc56eaced8d6174c),
    ),
    (
        f64::from_bits(0xbfcabb2ddc99dea3),
        f64::from_bits(0x3c1e740f6be131a0),
    ),
    (
        f64::from_bits(0xbfc9e63b54518c2b),
        f64::from_bits(0xbc68007f67064c66),
    ),
    (
        f64::from_bits(0xbfc9123c477b4753),
        f64::from_bits(0x3c4851e193a33010),
    ),
    (
        f64::from_bits(0xbfc83f311431011d),
        f64::from_bits(0x3c5612402711bce5),
    ),
    (
        f64::from_bits(0xbfc76d15003d039f),
        f64::from_bits(0xbc6801b9ef443445),
    ),
    (
        f64::from_bits(0xbfc69be7e19e5c62),
        f64::from_bits(0xbc498d8b3c933c59),
    ),
    (
        f64::from_bits(0xbfc5cba5b3429e46),
        f64::from_bits(0x3c57bb0179c85311),
    ),
    (
        f64::from_bits(0xbfc4fc4dd1804c9d),
        f64::from_bits(0xbc5c39d38fc474e1),
    ),
    (
        f64::from_bits(0xbfc42ddc5645dfd1),
        f64::from_bits(0x3c66e0540be26ec7),
    ),
    (
        f64::from_bits(0xbfc36053acb85005),
        f64::from_bits(0xbc6ae315fe4456ea),
    ),
    (
        f64::from_bits(0xbfc293acc3d2e63a),
        f64::from_bits(0xbc62d0a9f01ba2c8),
    ),
    (
        f64::from_bits(0xbfc1c7e6ee3b6ef1),
        f64::from_bits(0xbc5b36b47900062e),
    ),
    (
        f64::from_bits(0xbfc0fd024d9262c7),
        f64::from_bits(0x3c54230ba613f6a5),
    ),
    (
        f64::from_bits(0xbfc032fc428ca0e8),
        f64::from_bits(0xbc64ac101e25a644),
    ),
    (
        f64::from_bits(0xbfbed39f88de66ab),
        f64::from_bits(0x3be206510029a4cb),
    ),
    (
        f64::from_bits(0xbfbd42fefb48f529),
        f64::from_bits(0xbc54cf59930829bb),
    ),
    (
        f64::from_bits(0xbfbbb4121bfeadc2),
        f64::from_bits(0xbc2ff9ba93a7ae92),
    ),
    (
        f64::from_bits(0xbfba26cad86dca9c),
        f64::from_bits(0x3c4f1acfc385622f),
    ),
    (
        f64::from_bits(0xbfb89b3452e6d2a0),
        f64::from_bits(0x3c33d73c990b4e19),
    ),
    (
        f64::from_bits(0xbfb711419ca7786c),
        f64::from_bits(0xbc23fe4e506748fe),
    ),
    (
        f64::from_bits(0xbfb588ef958a7750),
        f64::from_bits(0xbc59456ee4d36ef8),
    ),
    (
        f64::from_bits(0xbfb4023c22952d6a),
        f64::from_bits(0xbc5c4b6ff4507fcb),
    ),
    (
        f64::from_bits(0xbfb27d25d790bfa6),
        f64::from_bits(0xbc17759b675711a2),
    ),
    (
        f64::from_bits(0xbfb0f9a55f757ae8),
        f64::from_bits(0xbc5841e2304c5a03),
    ),
    (
        f64::from_bits(0xbfaeef7c2fd5827b),
        f64::from_bits(0x3c4428c39c6d6079),
    ),
    (
        f64::from_bits(0xbfabeec6a414b311),
        f64::from_bits(0x3c413e6593d7d372),
    ),
    (
        f64::from_bits(0xbfa8f134ff846388),
        f64::from_bits(0xbc25062fe901d4de),
    ),
    (
        f64::from_bits(0xbfa5f6b99b4de77a),
        f64::from_bits(0xbc479c315b33f904),
    ),
    (
        f64::from_bits(0xbfa2ff489b7bd1c1),
        f64::from_bits(0xbc4a3b91e2d4f600),
    ),
    (
        f64::from_bits(0xbfa00ae8ec807ac9),
        f64::from_bits(0xbc009d4a19b92d97),
    ),
    (
        f64::from_bits(0xbf9a33106d0d560c),
        f64::from_bits(0x3c30efbd9989b51f),
    ),
    (
        f64::from_bits(0xbf94564fdf6c4f17),
        f64::from_bits(0x3c201d43ab789963),
    ),
    (
        f64::from_bits(0xbf8cfef77ba1e7ed),
        f64::from_bits(0xbbf81b7e69d4303d),
    ),
    (
        f64::from_bits(0xbf815cf43aa379f8),
        f64::from_bits(0xbc1b5cfb765c88c6),
    ),
    (
        f64::from_bits(0xbf671b1a61c1d295),
        f64::from_bits(0xbbda87405eee1393),
    ),
    (
        f64::from_bits(0x3f7709b3c0739266),
        f64::from_bits(0xbc1e83d83e2e5330),
    ),
    (
        f64::from_bits(0x3f91362ca52f159b),
        f64::from_bits(0x3c2f4fd4206b7915),
    ),
    (
        f64::from_bits(0x3f9c936303fed7b3),
        f64::from_bits(0xbc2dacdc9920024c),
    ),
    (
        f64::from_bits(0x3fa3ed313f4220a1),
        f64::from_bits(0xbc4ad1fc3989817a),
    ),
    (
        f64::from_bits(0x3fa985beb5656d6d),
        f64::from_bits(0xbc4203bedd60ead6),
    ),
    (
        f64::from_bits(0x3faf1389b1aee916),
        f64::from_bits(0xbc39f9116064d773),
    ),
    (
        f64::from_bits(0x3fb24b5ba22fdc5b),
        f64::from_bits(0xbc58dcb5d0d7f0df),
    ),
    (
        f64::from_bits(0x3fb507b7c5d54649),
        f64::from_bits(0xbc3d8280ac1db558),
    ),
    (
        f64::from_bits(0x3fb7beef94a27f47),
        f64::from_bits(0xbc316d529077b333),
    ),
    (
        f64::from_bits(0x3fba71117193d6a0),
        f64::from_bits(0xbc5bcff50b302e76),
    ),
    (
        f64::from_bits(0x3fbd1e360a7d0cf8),
        f64::from_bits(0x3c1538c7def215a7),
    ),
    (
        f64::from_bits(0x3fbfc66b4f810a4a),
        f64::from_bits(0xbc5273d1bbd871cf),
    ),
    (
        f64::from_bits(0x3fc134e18c177860),
        f64::from_bits(0xbc6e79c649d44ad6),
    ),
    (
        f64::from_bits(0x3fc2842a09747093),
        f64::from_bits(0xbc6f360ce7103035),
    ),
    (
        f64::from_bits(0x3fc3d1141c5a15f4),
        f64::from_bits(0x3c60350eef8539a6),
    ),
    (
        f64::from_bits(0x3fc51bab1a859e21),
        f64::from_bits(0x3c4cb749afe2d765),
    ),
    (
        f64::from_bits(0x3fc663f77b0aa466),
        f64::from_bits(0x3c4c739da2b96f83),
    ),
    (
        f64::from_bits(0x3fc7a9feeb8f3cee),
        f64::from_bits(0x3c6f9e563705dc8b),
    ),
    (
        f64::from_bits(0x3fc8edcae5912968),
        f64::from_bits(0x3c6fd7e4c170a839),
    ),
    (
        f64::from_bits(0x3fca2f62b69066e6),
        f64::from_bits(0xbc6d289d102f7a92),
    ),
    (
        f64::from_bits(0x3fcb6ecfe40f7152),
        f64::from_bits(0x3c41c8427f360321),
    ),
    (
        f64::from_bits(0x3fccac17056551a6),
        f64::from_bits(0xbc24dae848c3158d),
    ),
    (
        f64::from_bits(0x3fcde73f1f4e7b62),
        f64::from_bits(0x3c6cb35e41c5c0aa),
    ),
    (
        f64::from_bits(0x3fcf2053ab6d06cd),
        f64::from_bits(0xbc62b4d62a58378d),
    ),
    (
        f64::from_bits(0x3fd02bab8c6857b6),
        f64::from_bits(0x3c73530ea675ea16),
    ),
    (
        f64::from_bits(0x3fd0c6296ef1d77b),
        f64::from_bits(0x3c723ad734c78dfd),
    ),
    (
        f64::from_bits(0x3fd15fa6b335beda),
        f64::from_bits(0xbc6b708e2bca9c7f),
    ),
    (
        f64::from_bits(0x3fd1f8264c466c04),
        f64::from_bits(0xbc76ba7561b2e210),
    ),
    (
        f64::from_bits(0x3fd28fab164e16e0),
        f64::from_bits(0xbc788a4e5387c8ad),
    ),
    (
        f64::from_bits(0x3fd326397a3df074),
        f64::from_bits(0x3c79875b73c3c883),
    ),
    (
        f64::from_bits(0x3fd3bbd3709f9e50),
        f64::from_bits(0x3c7c923238704126),
    ),
    (
        f64::from_bits(0x3fd4507c9c2d4eaa),
        f64::from_bits(0x3c72f65fda2cb031),
    ),
    (
        f64::from_bits(0x3fd4e438e277e907),
        f64::from_bits(0x3c72902f6fd17434),
    ),
    (
        f64::from_bits(0x3fd5770985ace7be),
        f64::from_bits(0xbc7c0b9c7f3c70fd),
    ),
    (
        f64::from_bits(0x3fd608f1452df215),
        f64::from_bits(0x3c671322d45024c4),
    ),
    (
        f64::from_bits(0x3fd699f4b833a278),
        f64::from_bits(0x3c7b638a09d4bbbe),
    ),
    (
        f64::from_bits(0x3fd72a15ed6ba6f7),
        f64::from_bits(0x3c71005b7cb0ad49),
    ),
    (
        f64::from_bits(0x3fd7b9573722efcd),
        f64::from_bits(0xbc72f7d227f0e413),
    ),
    (
        f64::from_bits(0x3fd847bc9a298ceb),
        f64::from_bits(0xbc75435f98650951),
    ),
    (
        f64::from_bits(0x3fd8d546b9ff470d),
        f64::from_bits(0xbc3cc3d5dc6be3ce),
    ),
    (
        f64::from_bits(0x3fd961f957d53cc5),
        f64::from_bits(0xbc402c9073df0446),
    ),
    (
        f64::from_bits(0x3fd9edd6d5912983),
        f64::from_bits(0xbc71abcb26f68b72),
    ),
    (
        f64::from_bits(0x3fda78e0f408f72c),
        f64::from_bits(0x3c79125d40708a73),
    ),
    (
        f64::from_bits(0x3fdb031ba842af1d),
        f64::from_bits(0xbc7b86b5d16b9e69),
    ),
    (
        f64::from_bits(0x3fdb8c89424e98a8),
        f64::from_bits(0x3c4bbbea603efbce),
    ),
    (
        f64::from_bits(0x3fdc152a7c434252),
        f64::from_bits(0xbc7cdcbf4d89615d),
    ),
    (
        f64::from_bits(0x3fdc9d0372c19054),
        f64::from_bits(0x3c6e46128fd56bbf),
    ),
    (
        f64::from_bits(0x3fdd241461db8335),
        f64::from_bits(0x3c66f5b9ef68eab3),
    ),
];
/// -log10(invc[i]) as (hi, lo): with r = z invc - 1, log10(z) = this + log10(1 + r).
const LOG10_C: [(f64, f64); 128] = [
    (
        f64::from_bits(0xbfc4abe0614cf589),
        f64::from_bits(0xbc48f4866dac2521),
    ),
    (
        f64::from_bits(0xbfc45b79ac15a5b8),
        f64::from_bits(0xbc6069abbfec9399),
    ),
    (
        f64::from_bits(0xbfc40b868481907b),
        f64::from_bits(0x3c6a05e5566e8ffc),
    ),
    (
        f64::from_bits(0xbfc3bc05ddb19f3f),
        f64::from_bits(0xbc66f87cbc0e3c3e),
    ),
    (
        f64::from_bits(0xbfc36cf64e4266b9),
        f64::from_bits(0xbc656cffc5e016a1),
    ),
    (
        f64::from_bits(0xbfc31e56676f47df),
        f64::from_bits(0xbc59ebeddf975a81),
    ),
    (
        f64::from_bits(0xbfc2d024f56b2c2f),
        f64::from_bits(0xbc6f67e1c55f7697),
    ),
    (
        f64::from_bits(0xbfc282619a7d2df9),
        f64::from_bits(0xbc6486385e649cf5),
    ),
    (
        f64::from_bits(0xbfc235099ee39488),
        f64::from_bits(0xbbea9cdd59523f6c),
    ),
    (
        f64::from_bits(0xbfc1e81d2b556342),
        f64::from_bits(0x3c5c83980dea3cf1),
    ),
    (
        f64::from_bits(0xbfc19b9ab0f97fd9),
        f64::from_bits(0xbc50ae07b4540f76),
    ),
    (
        f64::from_bits(0xbfc14f803dca338e),
        f64::from_bits(0xbc471dbb1c162139),
    ),
    (
        f64::from_bits(0xbfc103ce0ef792a0),
        f64::from_bits(0x3c6537b00acd6405),
    ),
    (
        f64::from_bits(0xbfc0b8822e1bbedf),
        f64::from_bits(0x3c6b9f8175a696c0),
    ),
    (
        f64::from_bits(0xbfc06d9bf1022500),
        f64::from_bits(0x3c6754f6f37d8cdf),
    ),
    (
        f64::from_bits(0xbfc02319f9a619c2),
        f64::from_bits(0xbc5864f1d0f1465e),
    ),
    (
        f64::from_bits(0xbfbfb1f622c9427e),
        f64::from_bits(0xbc3ef8b11ac1a15c),
    ),
    (
        f64::from_bits(0xbfbf1e7d1bce58c3),
        f64::from_bits(0xbc4a512309cab5c6),
    ),
    (
        f64::from_bits(0xbfbe8bc756166af2),
        f64::from_bits(0x3c4904d63ad881c0),
    ),
    (
        f64::from_bits(0xbfbdf9d1653129c9),
        f64::from_bits(0x3c53cfc826f8bab8),
    ),
    (
        f64::from_bits(0xbfbd689b7c4ab238),
        f64::from_bits(0x3c1146f504d34b8c),
    ),
    (
        f64::from_bits(0xbfbcd82063658b1c),
        f64::from_bits(0x3c41d09e8236ac59),
    ),
    (
        f64::from_bits(0xbfbc4862237e2330),
        f64::from_bits(0x3c500300d1be5e0f),
    ),
    (
        f64::from_bits(0xbfbbb95b50f7bff0),
        f64::from_bits(0xbc55111699ca5f95),
    ),
    (
        f64::from_bits(0xbfbb2b0b61d5ca41),
        f64::from_bits(0x3c41aee1c13a0692),
    ),
    (
        f64::from_bits(0xbfba9d7180105d15),
        f64::from_bits(0x3c274ef5975d00c6),
    ),
    (
        f64::from_bits(0xbfba108ba20b29c8),
        f64::from_bits(0x3c523d60c3d106a5),
    ),
    (
        f64::from_bits(0xbfb98456d68eb234),
        f64::from_bits(0x3c422596a59dbc24),
    ),
    (
        f64::from_bits(0xbfb8f8d17758225f),
        f64::from_bits(0xbc5878838d927da8),
    ),
    (
        f64::from_bits(0xbfb86dfb1576ca41),
        f64::from_bits(0x3c43b0022627de1f),
    ),
    (
        f64::from_bits(0xbfb7e3d0972f3dc6),
        f64::from_bits(0xbc5bb2e8f94fabf9),
    ),
    (
        f64::from_bits(0xbfb75a505e7b44af),
        f64::from_bits(0x3c5a16608787d8c8),
    ),
    (
        f64::from_bits(0xbfb6d17a819000bf),
        f64::from_bits(0x3c5e1b97804aa2c9),
    ),
    (
        f64::from_bits(0xbfb6494c25d676b1),
        f64::from_bits(0x3c5558ae0ee66d00),
    ),
    (
        f64::from_bits(0xbfb5c1c37f3bf0f9),
        f64::from_bits(0xbc21ddf62ffc22dd),
    ),
    (
        f64::from_bits(0xbfb53adf3667164e),
        f64::from_bits(0xbc59c266edf996a8),
    ),
    (
        f64::from_bits(0xbfb4b49e10098c79),
        f64::from_bits(0x3c28dd8163e67587),
    ),
    (
        f64::from_bits(0xbfb42efe04725e68),
        f64::from_bits(0xbc3c972c4f05e337),
    ),
    (
        f64::from_bits(0xbfb3a9ff639086b0),
        f64::from_bits(0xbc41bb8d8bd5b689),
    ),
    (
        f64::from_bits(0xbfb3259d6a041cf5),
        f64::from_bits(0x3c418c618defb7fb),
    ),
    (
        f64::from_bits(0xbfb2a1d901ac1932),
        f64::from_bits(0xbc3ad93c8e424cdd),
    ),
    (
        f64::from_bits(0xbfb21eaf2e68cd2f),
        f64::from_bits(0xbc305e348f083ae9),
    ),
    (
        f64::from_bits(0xbfb19c2089514839),
        f64::from_bits(0x3c54446c58483254),
    ),
    (
        f64::from_bits(0xbfb11a28bac37540),
        f64::from_bits(0xbc3b12ba66bdaf93),
    ),
    (
        f64::from_bits(0xbfb098ca067d39b3),
        f64::from_bits(0xbc45c3f09067b334),
    ),
    (
        f64::from_bits(0xbfb018011eec88c1),
        f64::from_bits(0xbc56d0705d48019d),
    ),
    (
        f64::from_bits(0xbfaf2f98342ef335),
        f64::from_bits(0xbc1f0ca9895daddd),
    ),
    (
        f64::from_bits(0xbfae3053590ed74a),
        f64::from_bits(0x3c396eeece3ff599),
    ),
    (
        f64::from_bits(0xbfad32341dc7ebce),
        f64::from_bits(0xbc23c6906acbc9d6),
    ),
    (
        f64::from_bits(0xbfac3534d11d4f85),
        f64::from_bits(0xbc3ac0144ce27f4a),
    ),
    (
        f64::from_bits(0xbfab3955407b2bc5),
        f64::from_bits(0x3c2d0eaac2a01d12),
    ),
    (
        f64::from_bits(0xbfaa3e9094c13661),
        f64::from_bits(0x3ba6147a114c82a7),
    ),
    (
        f64::from_bits(0xbfa944e608ddd568),
        f64::from_bits(0x3c21bee12caced35),
    ),
    (
        f64::from_bits(0xbfa84c50eb05b87b),
        f64::from_bits(0xbc41dd0bcb24299d),
    ),
    (
        f64::from_bits(0xbfa754d424bf0ed2),
        f64::from_bits(0x3c40fab90267f290),
    ),
    (
        f64::from_bits(0xbfa65e6733c3633f),
        f64::from_bits(0x3c27e59c5e826ebc),
    ),
    (
        f64::from_bits(0xbfa56909475607fe),
        f64::from_bits(0x3c46f8d8889baa73),
    ),
    (
        f64::from_bits(0xbfa474ba87f49ee1),
        f64::from_bits(0x3c4aa836cd721e41),
    ),
    (
        f64::from_bits(0xbfa38177cd4dc742),
        f64::from_bits(0xbc014c37e1ce5737),
    ),
    (
        f64::from_bits(0xbfa28f3b07984eb0),
        f64::from_bits(0xbc4a4e251be15a4b),
    ),
    (
        f64::from_bits(0xbfa19e076c8a03b2),
        f64::from_bits(0xbc4bfe223b94818c),
    ),
    (
        f64::from_bits(0xbfa0adda1fd1b299),
        f64::from_bits(0xbc4043ed7aaf0b22),
    ),
    (
        f64::from_bits(0xbf9f7d5550f1b358),
        f64::from_bits(0xbc3ae318cdd914d3),
    ),
    (
        f64::from_bits(0xbf9da0ff751dd923),
        f64::from_bits(0xbc3d63d0a2cc48ba),
    ),
    (
        f64::from_bits(0xbf9bc6a3199ac434),
        f64::from_bits(0xbc342d96e34b0ecd),
    ),
    (
        f64::from_bits(0xbf99ee3c7aefceaa),
        f64::from_bits(0xbc31aa682c4cbf94),
    ),
    (
        f64::from_bits(0xbf9817c9101e2473),
        f64::from_bits(0x3c29c216b6ea0249),
    ),
    (
        f64::from_bits(0xbf96434722970096),
        f64::from_bits(0xbc3df682f48c2704),
    ),
    (
        f64::from_bits(0xbf9470adde2f03c1),
        f64::from_bits(0x3c0f15fcffce531d),
    ),
    (
        f64::from_bits(0xbf92a001506f09ee),
        f64::from_bits(0x3c3d316d5f13c8a5),
    ),
    (
        f64::from_bits(0xbf90d13233af0d3d),
        f64::from_bits(0xbc36a0ec5c37d589),
    ),
    (
        f64::from_bits(0xbf8e088e2cc8bc70),
        f64::from_bits(0x3c271ddbeac0618b),
    ),
    (
        f64::from_bits(0xbf8a726f80e981ba),
        f64::from_bits(0xbc2b823b2f4da9e4),
    ),
    (
        f64::from_bits(0xbf86dffa1c17d4b8),
        f64::from_bits(0xbc2a8e2eaf87135e),
    ),
    (
        f64::from_bits(0xbf8351365490c00c),
        f64::from_bits(0xbc2c05e915a762d8),
    ),
    (
        f64::from_bits(0xbf7f8c1c27f745b4),
        f64::from_bits(0x3c1947e70c56df63),
    ),
    (
        f64::from_bits(0xbf787d0639bf47b4),
        f64::from_bits(0x3c1c88108ac9e93b),
    ),
    (
        f64::from_bits(0xbf7175123fbfb748),
        f64::from_bits(0x3c1a203990975b3b),
    ),
    (
        f64::from_bits(0xbf64e842097b3283),
        f64::from_bits(0xbbeb3e5e9649cb7b),
    ),
    (
        f64::from_bits(0xbf4bd27e68d2c752),
        f64::from_bits(0xbbde542b5ce63ccb),
    ),
    (
        f64::from_bits(0x3f5bbd8a8016c065),
        f64::from_bits(0xbb9e5d24f23f8838),
    ),
    (
        f64::from_bits(0x3f74b99008f562be),
        f64::from_bits(0xbc1807fcbc3d60c1),
    ),
    (
        f64::from_bits(0x3f81344d3c4978cb),
        f64::from_bits(0xbc1e7dbc25688156),
    ),
    (
        f64::from_bits(0x3f87fe729a7e6e2d),
        f64::from_bits(0xbc132ac1b98ab4c6),
    ),
    (
        f64::from_bits(0x3f8ebb69b158f5a7),
        f64::from_bits(0xbc0ea4b2f33797dc),
    ),
    (
        f64::from_bits(0x3f92b5b607fee75e),
        f64::from_bits(0xbc0c659ee0ce403b),
    ),
    (
        f64::from_bits(0x3f9607532bb61434),
        f64::from_bits(0xbc1d13ceccc3a5ff),
    ),
    (
        f64::from_bits(0x3f9952a46b187cb7),
        f64::from_bits(0x3c3993d3882b84ca),
    ),
    (
        f64::from_bits(0x3f9c97c4a51c86a4),
        f64::from_bits(0x3c3d4859ffec83b9),
    ),
    (
        f64::from_bits(0x3f9fd6c52c83de7f),
        f64::from_bits(0xbc255312009e6ac9),
    ),
    (
        f64::from_bits(0x3fa187e1dc5d43e2),
        f64::from_bits(0x3c0fd455c89875ba),
    ),
    (
        f64::from_bits(0x3fa32168891baed6),
        f64::from_bits(0xbc4757130f43d5aa),
    ),
    (
        f64::from_bits(0x3fa4b8015a6f017d),
        f64::from_bits(0xbc37dec63d8a5591),
    ),
    (
        f64::from_bits(0x3fa64bb9f821c086),
        f64::from_bits(0x3c3ec8bdbd73f8ea),
    ),
    (
        f64::from_bits(0x3fa7dc98634643f9),
        f64::from_bits(0xbc3137108108f477),
    ),
    (
        f64::from_bits(0x3fa96aaa41e74e91),
        f64::from_bits(0xbc4af7722f125953),
    ),
    (
        f64::from_bits(0x3faaf5f9c570741c),
        f64::from_bits(0xbc26622b4c769626),
    ),
    (
        f64::from_bits(0x3fac7e8dc43fc936),
        f64::from_bits(0xbbd8cedddceaaa59),
    ),
    (
        f64::from_bits(0x3fae0471a6ea6a58),
        f64::from_bits(0x3c2bc106154893b8),
    ),
    (
        f64::from_bits(0x3faf87ae388a84cf),
        f64::from_bits(0xbc3ff8e71eafe3e5),
    ),
    (
        f64::from_bits(0x3fb084277816fa6b),
        f64::from_bits(0x3c5883b32f3ae411),
    ),
    (
        f64::from_bits(0x3fb1432caa8a68eb),
        f64::from_bits(0x3c4e804584f3d9b6),
    ),
    (
        f64::from_bits(0x3fb200eaed5dbf70),
        f64::from_bits(0xbc4a227bacdb7989),
    ),
    (
        f64::from_bits(0x3fb2bd692932a1f7),
        f64::from_bits(0x3c5016c2dc9b9912),
    ),
    (
        f64::from_bits(0x3fb378a8d527e15c),
        f64::from_bits(0xbc3bfe79e7b2d555),
    ),
    (
        f64::from_bits(0x3fb432afa3ade7c2),
        f64::from_bits(0xbc50f69492689ea9),
    ),
    (
        f64::from_bits(0x3fb4eb81726ad85e),
        f64::from_bits(0x3c58f00f2847e086),
    ),
    (
        f64::from_bits(0x3fb5a321ce9120a0),
        f64::from_bits(0xbc301e1c1b600972),
    ),
    (
        f64::from_bits(0x3fb6599429be0a31),
        f64::from_bits(0x3c5c6850415b9c51),
    ),
    (
        f64::from_bits(0x3fb70eddd3535332),
        f64::from_bits(0x3c5397f7dc67b7cc),
    ),
    (
        f64::from_bits(0x3fb7c3012ad71a4d),
        f64::from_bits(0x3c37708257dbe75f),
    ),
    (
        f64::from_bits(0x3fb8760290fe7136),
        f64::from_bits(0xbc31811edea65270),
    ),
    (
        f64::from_bits(0x3fb927e6b6f9c6f2),
        f64::from_bits(0xbc3f70dfda0d033f),
    ),
    (
        f64::from_bits(0x3fb9d8af20b9e2fd),
        f64::from_bits(0xbc5ae8f5ba1b3a35),
    ),
    (
        f64::from_bits(0x3fba885f1d336c1f),
        f64::from_bits(0xbc4698344dd6f4cc),
    ),
    (
        f64::from_bits(0x3fbb36fc3381d4fc),
        f64::from_bits(0x3c44d03320530a0f),
    ),
    (
        f64::from_bits(0x3fbbe488ddd43a37),
        f64::from_bits(0x3c5d586dc0ef44a2),
    ),
    (
        f64::from_bits(0x3fbc9107e7c68d82),
        f64::from_bits(0xbc4d3dae155c5642),
    ),
    (
        f64::from_bits(0x3fbd3c7e28293005),
        f64::from_bits(0x3c5659d35ab6ff6d),
    ),
    (
        f64::from_bits(0x3fbde6ec63db8496),
        f64::from_bits(0xbc2cd1b5b8f78154),
    ),
    (
        f64::from_bits(0x3fbe905720417898),
        f64::from_bits(0xbc4b588464b30ecf),
    ),
    (
        f64::from_bits(0x3fbf38c13bbecb3f),
        f64::from_bits(0xbc59290f3197ef56),
    ),
    (
        f64::from_bits(0x3fbfe02cd2c72d41),
        f64::from_bits(0x3c5d615390916a5c),
    ),
    (
        f64::from_bits(0x3fc0434f5493f526),
        f64::from_bits(0xbc62e05470149260),
    ),
    (
        f64::from_bits(0x3fc0960cc3e5b37e),
        f64::from_bits(0xbc6f91fbf1f272a4),
    ),
    (
        f64::from_bits(0x3fc0e84f27621687),
        f64::from_bits(0xbc582acfd6e2f3e9),
    ),
    (
        f64::from_bits(0x3fc13a18f8c7f705),
        f64::from_bits(0x3c65db88e3d87002),
    ),
    (
        f64::from_bits(0x3fc18b6a5c41cfcb),
        f64::from_bits(0x3c5efee6d06feb9b),
    ),
];

const INV_LN2_HI: f64 = f64::from_bits(0x3ff71547652b82fe);
const INV_LN2_LO: f64 = f64::from_bits(0x3c7777d0ffda0d24);
const INV_LN10_HI: f64 = f64::from_bits(0x3fdbcb7b1526e50e);
const INV_LN10_LO: f64 = f64::from_bits(0x3c695355baaafad3);
// log10(2) split so that k * LOG10_2_HI is exact for |k| <= 1075.
const LOG10_2_HI: f64 = f64::from_bits(0x3fd3_4413_509f_6000);
const LOG10_2_LO: f64 = f64::from_bits(0x3d59_fef3_11f1_2b36);

/// |k| <= 1 in ln's reduction x = 2^k z: x in [0x1.6p-2, 0x1.6p+1).
const K1_LO: u64 = 0x3fd6_0000_0000_0000;
const K1_HI: u64 = 0x4006_0000_0000_0000;

// A bit pattern outside the positive normalized encoding, including the
// sign-extended exponents used for subnormals.
const LN_SPECIAL: u64 = (-0.0f64).to_bits();

// Each exact power of ten lands in a different row of the log table.
// log10(1) is handled separately in the near-one path.
const LOG10_EXACT: [u64; N as usize] = {
    // This bit pattern cannot occur for a positive normal or for the
    // sign-extended exponent of a normalized subnormal (0 through -51).
    const EMPTY: u64 = (-0.0f64).to_bits();
    let mut table = [EMPTY; N as usize];
    let mut n = 1;
    while n < super::exp10::POWERS_OF_TEN.len() {
        let ix = super::exp10::POWERS_OF_TEN[n].to_bits();
        let i = ((ix.wrapping_sub(OFF) >> (52 - LOG_TABLE_BITS)) & (N - 1)) as usize;
        assert!(table[i] == EMPTY);
        table[i] = ix;
        n += 1;
    }
    table
};

/// Marks the enclosing branch as the less likely one, so that the common
/// path (|k| >= 2) is laid out first.
#[cold]
#[inline(always)]
fn branch_hint_unlikely() {}

#[inline(always)]
const fn log_base<const TEN: bool>() -> super::fixed::Base {
    if TEN {
        super::fixed::Base::Ten
    } else {
        super::fixed::Base::Two
    }
}

/// log2(x) (`TEN` false) or log10(x) (`TEN` true).
///
/// With ln's reduction x = 2^k z, r = z invc - 1 (z invc = 1 + r exactly):
/// log_b(x) = k log_b(2) + log_b(1/invc) + (r + r^2 P(r)) / ln(b), with P
/// ln's polynomial. The table value and the leading products are
/// double-doubles and the sum is rounded once, so there is no full
/// double-double product after ln. In ln's near-1 window, ln(x) as a
/// double-double times 1/ln(b).
#[inline(always)]
pub(crate) fn log2_or_log10<const HW: bool, const TEN: bool>(x: f64) -> f64 {
    let ix = f64_to_bits(x);
    if ix.wrapping_sub(K1_LO) < K1_HI - K1_LO {
        branch_hint_unlikely();
        if ix.wrapping_sub(NEAR1_LO) < (NEAR1_HI - NEAR1_LO) {
            if ix == f64_to_bits(1.0) {
                return 0.0; // +0 in every rounding mode
            }
            let (mh, ml) = if TEN {
                (INV_LN10_HI, INV_LN10_LO)
            } else {
                (INV_LN2_HI, INV_LN2_LO)
            };
            let (h, l) = ln1p_near1::<HW>(x - 1.0);
            let p = h * mh;
            let e = super::mla::<HW>(l, mh, super::mul_err::<HW>(h, mh, p) + h * ml);
            return super::log_precision::finish_log(ix, p, e, log_base::<TEN>());
        }
        return log_b_table::<HW, TEN, true>(ix);
    }
    let top = (ix >> 48) as u32;
    if top.wrapping_sub(0x0010) >= 0x7ff0 - 0x0010 {
        let (ix2, special) = log_special(ix);
        if let Some(value) = special {
            return value;
        }
        return log_b_table::<HW, TEN, false>(ix2);
    }
    log_b_table::<HW, TEN, false>(ix)
}

/// log2_or_log10 outside the near-1 window, for the bits of a positive
/// normal x; `ACC` (|k| <= 1) corrects the reduced argument's rounding.
#[inline(always)]
fn log_b_table<const HW: bool, const TEN: bool, const ACC: bool>(ix: u64) -> f64 {
    let (mh, ml) = if TEN {
        (INV_LN10_HI, INV_LN10_LO)
    } else {
        (INV_LN2_HI, INV_LN2_LO)
    };
    let tmp = ix.wrapping_sub(OFF);
    let i = ((tmp >> (52 - LOG_TABLE_BITS)) & (N - 1)) as usize;
    let k = ((tmp as i64) >> 52) as i32;
    if TEN && !ACC && ix == LOG10_EXACT[i] {
        // For x = 10^n, e = floor(n * log2(10)). Over these 22 binades,
        // the inverse map is n = floor(e * 77 / 256) + 1.
        let e = (ix >> 52) as u32 - 1023;
        return f64::from(((e * 77) >> 8) + 1);
    }
    if !TEN && ix << 12 == 0 {
        return k as f64; // log2(2^k), exact (and without INEXACT)
    }
    let iz = ix.wrapping_sub(tmp & (0xfff_u64 << 52));
    let invc = f64_from_bits(LOG_INVC_U64[i]);
    let z = f64_from_bits(iz);
    let (r, rlin, rl) = reduce::<HW, ACC>(z, invc, i, -0.0); // x + -0.0 is x
    // Here the linear term is on the critical path (r / ln(b) leads the
    // final sum): take r itself, with rlin - r (exact) moved into rl.
    let rl = if ACC { (rlin - r) + rl } else { rl };
    let kd = k as f64;
    let (ch, cl) = if TEN { LOG10_C[i] } else { LOG2_C[i] };
    // t = k log_b(2) + log_b(c): k log_b(2) is 0 or at least 0.3 in
    // magnitude, above |log_b(c)| (<= 0.16 for log10; for log2 |log2(c)| <=
    // 0.53 and k = 0 or |k| >= 1), so the fast two-sum is exact.
    let mut tl = 0.0;
    let th = if TEN {
        fasttwosum(kd * LOG10_2_HI, ch, &mut tl)
    } else {
        fasttwosum(kd, ch, &mut tl)
    };
    let cl = if TEN { cl + kd * LOG10_2_LO } else { cl };
    let tl = if ACC {
        tl + super::mla::<HW>(rl, mh, cl)
    } else {
        tl + cl
    };
    // r / ln(b) as a double-double; outside the near-1 window |r / ln(b)|
    // <= 2^-7.4 is below |t| (at least ~0.03), so the fast two-sum is exact.
    let hi = r * mh;
    let lo = super::mul_err::<HW>(r, mh, hi) + r * ml;
    let mut e = 0.0;
    let sh = fasttwosum(th, hi, &mut e);
    let poly = eval_poly::<HW>(r, r * r);
    super::log_precision::finish_log(ix, sh, (e + lo + tl) + poly * mh, log_base::<TEN>())
}

#[inline(always)]
pub(crate) fn ln_dd<const HW: bool>(x: f64) -> (f64, f64) {
    ln_parts::<HW>(x).1
}

#[inline(always)]
fn ln_parts<const HW: bool>(x: f64) -> (u64, (f64, f64)) {
    // Return the normalized encoding for the directed fallback. LN_SPECIAL
    // marks an exact or exceptional result already in the high part.
    let ix = x.to_bits();
    if ix.wrapping_sub(K1_LO) < K1_HI - K1_LO {
        branch_hint_unlikely();
        if ix.wrapping_sub(NEAR1_LO) < (NEAR1_HI - NEAR1_LO) {
            if ix == f64_to_bits(1.0) {
                return (LN_SPECIAL, (0.0, 0.0));
            }
            return (ix, ln1p_near1::<HW>(x - 1.0)); // x - 1 is exact
        }
        return (ix, ln_table::<HW, true>(ix));
    }

    // Fast path for exact powers of two (positive normals only).
    if (ix & 0x8000_0000_0000_0000) == 0 {
        let mant = ix & 0x000f_ffff_ffff_ffff;
        let exp = (ix >> 52) & 0x7ff;
        if mant == 0 && exp != 0 && exp != 0x7ff {
            let k = exp as i32 - 1023;
            let kd = k as f64;
            return (ix, (kd * LN2_HI, kd * LN2_LO));
        }
    }

    let top = (ix >> 48) as u32;
    if top.wrapping_sub(0x0010) >= 0x7ff0 - 0x0010 {
        let (ix2, special) = log_special(ix);
        if let Some(value) = special {
            return (LN_SPECIAL, (value, 0.0));
        }
        return (ix2, ln_table::<HW, false>(ix2));
    }
    (ix, ln_table::<HW, false>(ix))
}

/// ln_dd outside the near-1 window, for the bits of a positive normal x:
/// k ln2 + log(c) + log1p(r). `ACC` (|k| <= 1) corrects the reduced
/// argument's rounding.
#[inline(always)]
pub(super) fn ln_table<const HW: bool, const ACC: bool>(ix: u64) -> (f64, f64) {
    let tmp = ix.wrapping_sub(OFF);
    let i = ((tmp >> (52 - LOG_TABLE_BITS)) & (N - 1)) as usize;
    let k = ((tmp as i64) >> 52) as i32;
    let iz = ix.wrapping_sub(tmp & (0xfff_u64 << 52));
    // Masked index guarantees bounds; avoid repeated bounds checks on hot path.
    let invc = unsafe { f64_from_bits(*LOG_INVC_U64.get_unchecked(i)) };
    let logc = unsafe { f64_from_bits(*LOG_LOGC_U64.get_unchecked(i)) };
    let z = f64_from_bits(iz);
    let kd = k as f64;
    let (r, rlin, rl) = reduce::<HW, ACC>(z, invc, i, kd * LN2_LO);

    // w = k ln2hi + log(c) is exact, and |w| > |r| (k = 0 only outside the
    // near-1 window, where |log c| > 0.06), so lo is hi's exact error.
    let w = kd * LN2_HI + logc;
    let hi = w + rlin;
    let lo = (w - hi + rlin) + rl;

    let poly = eval_poly::<HW>(r, r * r);
    (hi, lo + poly)
}

/// The reduced argument z invc - 1 (z/c - 1, c = chi + clo = 1/invc to
/// 2^-109) as (r, rlin, rl): r for the polynomial, and with `ACC`
/// rlin + rl = z invc - 1 to about 2^-66 for the linear term, where rlin is
/// r to within 2^-13 r (so rlin - r is exact) and |rl| < 2^-13; `extra` is
/// added to rl.
///
/// r alone is up to 2^-61 off (2^-60 without FMA, from two roundings), as
/// much as 0.03-0.06 ULP of ln, log2 and log10 for |k| <= 1, which the
/// directed rounding modes add to their full ULP (for |k| >= 2, |ln x| > 1
/// and it is below 0.004 ULP). rl is computed beside the polynomial in r,
/// which is the longer chain.
#[inline(always)]
fn reduce<const HW: bool, const ACC: bool>(
    z: f64,
    invc: f64,
    i: usize,
    extra: f64,
) -> (f64, f64, f64) {
    // SAFETY (table reads): i < N, the tables' length (masked index).
    if HW {
        let r = super::fma_t::<HW>(z, invc, -1.0);
        if !ACC {
            return (r, r, extra);
        }
        // z invc - 1 = (p - 1) + pl exactly, with p = z invc rounded: p - 1
        // is exact (Sterbenz). The polynomial still takes r (the error of
        // r^2 P(r) from r - (p - 1 + pl) is below 2^-69).
        let p = z * invc;
        let pl = super::mul_err::<HW>(z, invc, p);
        (r, p - 1.0, pl + extra)
    } else {
        // Without FMA, the split c = chi + clo makes (z - chi - clo) invc
        // about as accurate (z - chi is exact).
        let chi = unsafe { f64_from_bits(*LOG_CHI_U64.get_unchecked(i)) };
        let clo = unsafe { f64_from_bits(*LOG_CLO_U64.get_unchecked(i)) };
        let d = z - chi;
        let r = (d - clo) * invc;
        if !ACC {
            return (r, r, extra);
        }
        // d is a multiple of 2^-53 below 2^-8 in magnitude (at most 46
        // bits), so its product with ih, invc rounded to a multiple of 2^-6
        // (7 bits), is exact; the rest is below 2^-13 (error 2^-66). Cheaper
        // than an exact product and a two-sum, and as accurate in the end.
        const C: f64 = f64::from_bits(0x42d8_0000_0000_0000); // 1.5 * 2^46
        let ih = (invc + C) - C;
        let a = d * ih;
        let t = d * (invc - ih) - clo * invc;
        (r, a, t + extra)
    }
}

const LOG_B1_HI: f64 = f64::from_bits(0x3fd5_5555_5000_0000); // 25 bits
const LOG_B1_LO: f64 = f64::from_bits(0x3e35_5555_dc00_0000); // B1 - B1_HI

/// ln(1 + r) as a double-double, for exact r with 2^-250 < |r| <= 0x1.09p-4
/// (ln's near-1 window; below the lower bound r^4 would underflow).
///
/// glibc's polynomial r - r^2/2 + r^3 (B1 + B2 r + ... + B10 r^8), with
/// r^2/2 and B1 r^3 (up to 2^-9.6 of the result) carried exactly or in
/// double-double, so that the error before the final rounding stays below
/// about 0.006 ULP in every rounding mode. (The directed modes add a full
/// ULP at that rounding; with only r^2/2 exact this was 0.02-0.025.)
#[inline(always)]
pub(crate) fn ln1p_near1<const HW: bool>(r: f64) -> (f64, f64) {
    use super::mla;
    // ln(1 + r) = r - r^2/2 + r^2 q, q = B1 r + r^2 Q(r).
    let r2 = r * r;
    let r4 = r2 * r2;
    // Q(r) = B2 + B3 r + ... + B10 r^8 in Estrin form; its rounding errors
    // are scaled by r^4 / ln(1 + r), below 2^-12.
    let c0 = mla::<HW>(LOG_B3, r, LOG_B2);
    let c1 = mla::<HW>(LOG_B5, r, LOG_B4);
    let c2 = mla::<HW>(LOG_B7, r, LOG_B6);
    let c3 = mla::<HW>(LOG_B10, r2, mla::<HW>(LOG_B9, r, LOG_B8));
    let d0 = mla::<HW>(c1, r2, c0);
    let d1 = mla::<HW>(c3, r2, c2);
    let q4 = mla::<HW>(d1, r4, d0);
    if HW {
        // r^2 = r2 + r2l and B1 r = qh + ql exactly.
        let r2l = super::mul_err::<HW>(r, r, r2);
        let qh = LOG_B1 * r;
        let ql = super::mul_err::<HW>(LOG_B1, r, qh);
        let w = -0.5 * r2;
        let hi = r + w;
        let lo = (r - hi) + w; // exact: |w| < |r|
        let small = mla::<HW>(-0.5, r2l, lo) + mla::<HW>(r2l, qh, r2 * ql);
        // r^2 q = r2 qh + the small terms, rounded once.
        let t = mla::<HW>(r4, q4, small);
        (hi, mla::<HW>(r2, qh, t))
    } else {
        // rhi^2 and B1_HI rhi are exact. Expand r^2 - r2 as
        // (rhi^2 - r2) + rlo (rhi + r) to recover the square's low part.
        let (rhi, rlo) = super::utils::split_26(r);
        let r2l = (rhi * rhi - r2) + rlo * (rhi + r);
        let w = -0.5 * r2;
        let hi = r + w;
        let lo = (r - hi) + w;
        let qh = LOG_B1_HI * rhi;
        let ql = LOG_B1_HI * rlo + LOG_B1_LO * r; // B1 r - qh
        let small = (lo - 0.5 * r2l) + (r2l * qh + r2 * ql);
        let t = r4 * q4 + small;
        (hi, r2 * qh + t)
    }
}

/// ln(h + l) as a double-double, for a positive double-double argument
/// with |l| <= ulp(h) / 2: ln_dd(h) plus the first-order correction l / h
/// (the next term, (l/h)^2 / 2, is below 2^-106).
#[inline(always)]
pub(crate) fn ln_of_dd<const HW: bool>(h: f64, l: f64) -> (f64, f64) {
    let (lh, ll) = ln_dd::<HW>(h);
    (lh, ll + l / h)
}

// Two binades of the logarithm table, with each center and reciprocal
// expressed in the original scale of x for log1p.
const LOG1P_OFFSET: u64 = 0x3fe0_0000_0000_0000;

#[derive(Clone, Copy)]
struct Log1pEntry {
    center: f64,
    center_lo: f64,
    invc: f64,
    invc_hi: f64,
    invc_lo: f64,
    log_hi: f64,
    log_lo: f64,
}

const fn log1p_entry(bin: usize) -> Log1pEntry {
    let ix = LOG1P_OFFSET + ((bin as u64) << (52 - LOG_TABLE_BITS));
    let tmp = ix.wrapping_sub(OFF);
    let i = ((tmp >> (52 - LOG_TABLE_BITS)) & (N - 1)) as usize;
    let k = ((tmp as i64) >> 52) as i32;
    let to_x = f64::from_bits(((1023 + k) as u64) << 52);
    let to_z = f64::from_bits(((1023 - k) as u64) << 52);
    let invc = f64::from_bits(LOG_INVC_U64[i]);
    let invc_hi = f64::from_bits(LOG_INVC_U64[i] & !((1u64 << 49) - 1));
    let clo = f64::from_bits(LOG_CLO_U64[i]);
    Log1pEntry {
        center: f64::from_bits(LOG_CHI_U64[i]) * to_x - 1.0,
        center_lo: clo * to_x,
        invc: invc * to_z,
        invc_hi: invc_hi * to_z,
        invc_lo: (invc - invc_hi) * to_z,
        log_hi: (k as f64) * LN2_HI + f64::from_bits(LOG_LOGC_U64[i]),
        log_lo: (k as f64) * LN2_LO - clo * invc,
    }
}

static LOG1P_TABLE: [Log1pEntry; (2 * N) as usize] = {
    let mut table = [log1p_entry(0); (2 * N) as usize];
    let mut bin = 1;
    while bin < table.len() {
        table[bin] = log1p_entry(bin);
        bin += 1;
    }
    table
};

/// ln(1 + x) without FMA for |x| >= 2^-4 and a rounded sum h in [1/2, 2).
/// Use h to pick the row and reduce x directly. Subtracting the scaled
/// center is exact by Sterbenz, so the reduction includes the low bits of
/// 1 + x. The difference is below 2^-7 and a multiple of 2^-56. Its product
/// with the four-bit high reciprocal is therefore exact.
#[inline(always)]
pub(super) fn log1p_table_soft(x: f64, h: f64) -> Option<(f64, f64)> {
    let bin = (h.to_bits().wrapping_sub(LOG1P_OFFSET) >> (52 - LOG_TABLE_BITS)) as usize;
    let entry = LOG1P_TABLE.get(bin)?;
    let d = x - entry.center;
    let r = (d - entry.center_lo) * entry.invc;
    let a = d * entry.invc_hi;
    let hi = entry.log_hi + a;
    let lo = (entry.log_hi - hi + a) + (d * entry.invc_lo + entry.log_lo);
    Some((hi, lo + eval_poly::<false>(r, r * r)))
}

/// ln(a + s + err / (2 s)) as a double-double, where s = sqrt(w) rounded,
/// err = w - s^2 (exact via fma, plus w's low part), and `a + s` is exact as
/// `ah + ae` (from two_sum). This is ln of a double-double whose low part is
/// ae + err / (2s); folding the square-root correction and the logarithm's
/// l / h correction into one division keeps the cost close to a plain log
/// (two dependent divisions made asinh/acosh slower than glibc).
#[inline(always)]
pub(crate) fn ln_sum_with_sqrt_corr<const HW: bool>(
    ah: f64,
    ae: f64,
    s: f64,
    err: f64,
) -> (f64, f64) {
    let (lh, ll) = ln_dd::<HW>(ah);
    let two_s = 2.0 * s;
    let c = super::mla::<HW>(two_s, ae, err) / (two_s * ah);
    (lh, ll + c)
}

/// ln(2x) + ln((1 + sqrt(1 ± 1/x²)) / 2) for 4 <= x < 2^32.
/// Evaluate the correction alongside the logarithm. For r = ±1/x²,
/// the correction C(r) = ln((1 + sqrt(1 + r)) / 2) has coefficients
/// (-1)^(n+1) binomial(2n, n) / (2 n 4^n).
#[inline(always)]
pub(super) fn ln_inverse_hyperbolic_large<const HW: bool, const ACOSH: bool>(x: f64) -> (f64, f64) {
    // 2x is finite and at least 8. Increment its exponent and use
    // the logarithm table directly.
    let twice = x.to_bits() + (1 << 52);
    let (h, l) = ln_table::<HW, false>(twice);

    // The square and reciprocal contribute at most 2^-52 relative
    // error (up to a second-order term). In directed modes the two
    // roundings have the same sign and partially cancel in the quotient.
    let r = 1.0 / (x * x);
    let r = if ACOSH { -r } else { r };

    let c = if ACOSH { ACOSH_CORR } else { ASINH_CORR };
    let r2 = r * r;
    let p0 = super::mla::<HW>(r, c[1], c[0]);
    let p2 = super::mla::<HW>(r, c[3], c[2]);
    let p4 = super::mla::<HW>(r, c[5], c[4]);
    let p6 = super::mla::<HW>(r, c[7], c[6]);
    let r4 = r2 * r2;
    let q0 = super::mla::<HW>(r2, p2, p0);
    let q1 = super::mla::<HW>(r2, p6, p4);
    let tail = r2 * super::mla::<HW>(r4, q1, q0);
    // Keep the small terms together before adding r/4. The correction,
    // log reduction and this addition fit in the 2^-57 relative interval.
    (h, 0.25 * r + (l + tail))
}

// Interpolate (C(r) - r/4) / r² at eight Chebyshev roots mapped to
// [0, 1/16] for asinh and [-1/16, 0] for acosh. Bound its eighth
// derivative divided by 8! by 0.01 / (1 - 1/16)^9 using the Taylor
// coefficients from degree ten onward. The interpolation remainder
// contributes less than 2^-60 to C(r).
const ASINH_CORR: [f64; 8] = [
    -0.09374999999999994,
    0.05208333333322961,
    -0.034179687465075576,
    0.024609370510935737,
    -0.01879854396967531,
    0.014952520070338236,
    -0.012084398404727338,
    0.008358792542345925,
];
const ACOSH_CORR: [f64; 8] = [
    -0.09374999999999992,
    0.05208333333349331,
    -0.03417968744636403,
    0.02460938183655198,
    -0.018798401413679177,
    0.014976729464444189,
    -0.012007060421977139,
    0.012821509810816593,
];

/// Natural logarithm (C `log`).
#[inline]
pub fn ln(x: f64) -> f64 {
    dispatch_fma!(ln_impl, ln_fma, x)
}

#[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
#[target_feature(enable = "fma")]
unsafe fn ln_fma(x: f64) -> f64 {
    ln_impl::<true>(x)
}

#[inline(always)]
fn ln_impl<const HW: bool>(x: f64) -> f64 {
    let (ix, (hi, lo)) = ln_parts::<HW>(x);
    if ix == LN_SPECIAL {
        return hi;
    }
    super::log_precision::finish_log(ix, hi, lo, super::fixed::Base::Natural)
}

/// r^2 (A0 + A1 r + ... + A4 r^4): ln(1 + r) - r for |r| < 2^-8.
#[inline(always)]
fn eval_poly<const HW: bool>(r: f64, r2: f64) -> f64 {
    if HW {
        // Estrin form: (A0 + A1 r) + r^2 (A2 + A3 r) + r^4 A4, three
        // dependent steps instead of Horner's four (the polynomial is the
        // longest chain in ln).
        let p01 = super::fma_t::<HW>(LOG_A1, r, LOG_A0);
        let p23 = super::fma_t::<HW>(LOG_A3, r, LOG_A2);
        let p = super::fma_t::<HW>(r2, super::fma_t::<HW>(r2, LOG_A4, p23), p01);
        r2 * p
    } else {
        let p = LOG_A0 + r * (LOG_A1 + r * (LOG_A2 + r * (LOG_A3 + r * LOG_A4)));
        r2 * p
    }
}

#[cold]
#[inline(never)]
fn log_special(ix: u64) -> (u64, Option<f64>) {
    let top = (ix >> 48) as u16;
    if (ix << 1) == 0 {
        return (ix, Some(super::utils::div_by_zero(-1.0)));
    }
    if ix == 0x7ff0_0000_0000_0000 {
        return (ix, Some(f64::INFINITY));
    }
    if (top & 0x8000) != 0 || (top & 0x7ff0) == 0x7ff0 {
        let x = f64::from_bits(ix);
        // A NaN (returned quieted), or x < 0 (NaN, INVALID).
        return (
            ix,
            Some(if x.is_nan() {
                x + x
            } else {
                super::domain_nan(x)
            }),
        );
    }
    // Positive subnormal: normalize on the bits (an FP `x * 2^52` here could be
    // speculated ahead of the checks above and raise OVERFLOW for huge x).
    let ix = super::subnormal_times_2p54_bits(ix).wrapping_sub(54u64 << 52);
    (ix, None)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Distance in representable steps between two finite doubles.
    fn steps(a: f64, b: f64) -> u64 {
        let key = |v: f64| {
            let u = v.to_bits() as i64;
            if u < 0 { i64::MIN - u } else { u }
        };
        key(a).abs_diff(key(b))
    }

    // The references are the platform libm (glibc's ln is within 0.52 ULP),
    // so a correctly rounded-ish result is at most one step away.
    #[test]
    fn test_ln_near_one() {
        let values = [
            0.9375, // LO boundary
            0.94, 0.99, 1.0, 1.01, 1.06, 1.0625, // Near HI boundary
        ];
        for &x in &values {
            let (actual, expected) = (ln(x), x.ln());
            assert!(
                steps(actual, expected) <= 1,
                "ln({x}) failed: got {actual}, expected {expected}"
            );
        }
    }

    #[test]
    fn test_ln_table_boundaries() {
        // Each table index's lower boundary, and the double just above it.
        for i in 0..N {
            let ix = (i << (52 - LOG_TABLE_BITS)) + OFF;
            for x in [f64_from_bits(ix), f64_from_bits(ix + 1)] {
                assert!(steps(ln(x), x.ln()) <= 1, "ln({x}) at index {i} failed");
            }
        }
    }
}
