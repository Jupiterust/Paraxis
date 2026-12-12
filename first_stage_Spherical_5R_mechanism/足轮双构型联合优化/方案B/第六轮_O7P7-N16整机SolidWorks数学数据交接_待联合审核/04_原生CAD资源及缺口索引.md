# 原生 CAD 资源与缺口索引 v1.0

本表核查原件路径和文件字节。装配引用关系取自历史原生读回。待 SolidWorks 专项获批，再用原装配打开后的外部引用报告复核缺失、抑制、轻量化及版本重定向。原件在原目录只读使用。

| 资源或缺口 | 用途 | 放行所需依据 |
|---|---|---|
| 四组球面 5R | 历史共面单腿装配、P0 的 20 条轴线提供配合基准。 | 两腿同手模块的实例映射、与 N16 整机机身安装变换须逐组复验。 |
| 臀部八台电机 | 设计已由 JP 完成。历史模型含参考电机。 | JP 或电机负责人提供实装版本号及法兰面、输出正向、外形接口；历史电机实测质量与 CAD 密度值单列。 |
| 机身、髋部座及电池 | 数学质量账有宿主与质心。 | 机身外形、安装孔位和定版号需由设计负责人确认；首版可用标注基准或简化体。 |
| CPE 与轮架 | 原生左右 E0 和绿标剖面足以定位夹持区。 | 核验 N16 夹持剖面、公差、防转、支承桥到 CPE 的载荷路径及工具空间。 |
| N16 双输出、曲柄与长杆 | 冻结轴线、眼心距、曲柄半径可驱动运动展示。 | 壳体、杆截面、夹持方式、杆端首碰、销及耳板装拆等待详细设计。B05/T04 的局部试装不继承。 |
| 支承链及轮 | 旧 AA2 对应件提供轴线和参考外形。 | 分清真实面、占用代理与允许包络。旋转自由轮相位未记录时保留空值，不能人为设为实测零位。 |
| 各配置完整变换 | 机身变换、足端观测量和主动角可从本交接表读取。 | 全部 CAD 实例逐姿态的局部零位变换及被动角尚待对应。用同一根零件的原生轴、点和第三定向基准恢复；缺乏唯一定位依据的实例保留未决。 |

### 文件清单

| 文件 | 角色 | 核查 | SHA-256 |
|---|---|---|---|
| [Paraxis_Dual5R_Coplanar_Master.SLDASM](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/Paraxis_Dual5R_Coplanar_Master.SLDASM>) | 历史球面机构源件/参考 | 与历史指纹一致 | `6C69333170B412D418FCE6F4A693CCC34B28D258C6D8B1184D7D2C61555A7860` |
| [CP_FL_C_pin.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FL_C_pin.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `E682DA8C334DC81A31DC29954BD1A19A6E6F94C16479968B5B8A2D94963003C6` |
| [CP_FL_CPE.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FL_CPE.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `2D9043201E11D749CC1035002523D054CEE4E0B3AE838C2B22F52B96C5C88330` |
| [CP_FL_E_pin.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FL_E_pin.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `D527841A893F47FE5544C4E3EA4DE60A4F3418DD882D3DF6F2256FC30ABE2536` |
| [CP_FL_G2_J2_pin.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FL_G2_J2_pin.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `F3A025A4933DDB08A2DBB6CAA9275150A662C715AFE4DBB733E91B33624C0CFC` |
| [CP_FL_G2_J2_thrust.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FL_G2_J2_thrust.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `3E7F9609717CDE16CC6850E05956B6159273C2B6E80239D9051F306F78582266` |
| [CP_FL_G2_J3_pin.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FL_G2_J3_pin.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `D206F9B96B70BF8735D47AF7FB92B160E044C5EE89634CB6E5335B85623F8DA6` |
| [CP_FL_G2_J3_thrust.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FL_G2_J3_thrust.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `085F7B92DF2A2302446FF5860C3E266B9871A9DFF8912A37265D02C39CF760B4` |
| [CP_FL_G2_J4_pin.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FL_G2_J4_pin.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `96B4629D8C73AFFDC543ACE006607CBA9D53C9BD5206400455C1FB405DD7AD82` |
| [CP_FL_G2_J4_thrust.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FL_G2_J4_thrust.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `F7973917DCC64E6952C50BB2E09A96524BCD05E632AAEC9D850C8C8CF5833A97` |
| [CP_FL_G2_L1.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FL_G2_L1.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `2F750C37C6CBA56E4C9C0C06991733D223CC779FE571879754429D6DF50DD42F` |
| [CP_FL_G2_L2.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FL_G2_L2.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `B3C7958ABBB1C7A8CCA90FADA5DF81A8DF4806724081EE402170581D036F02C7` |
| [CP_FL_G2_L3.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FL_G2_L3.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `7A2BE46AE486F7BF466316EA1112AE06F20A651C7C047D801C66DB598DCF4956` |
| [CP_FL_G2_L4.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FL_G2_L4.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `8C4D80D9B7BD2563BCBF6AE8FBDC3BB152736A2CB514C74C00CA12C140E82623` |
| [CP_FL_OC_fork.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FL_OC_fork.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `C4137F8AF2753A53F1EC05E27F8744F0724D6CAD70D74292081BDEBCFBF1DD78` |
| [CP_FLB_Phi_BR_B_axial_thrust_shim.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FLB_Phi_BR_B_axial_thrust_shim.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `BFF4DA99328499F444A7118C2C577FFD19FD5F0C8148938AFAB4D530D7EAF1FA` |
| [CP_FLB_Phi_BR_B_Flat_D5_circlip_envelope.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FLB_Phi_BR_B_Flat_D5_circlip_envelope.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `65E5D9DD337FF6E9A8B0B8A81E56B3B0D982B7A84D9F7881A5CAF87652959966` |
| [CP_FLB_Phi_BR_B_Flat_D5_pin.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FLB_Phi_BR_B_Flat_D5_pin.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `EC5BB6F2C1E90641C38621025D8DF2E48089F7932DD64E5E0EECC379DD173B80` |
| [CP_FLB_Phi_BR_B_Flat_D5_retaining_washer.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FLB_Phi_BR_B_Flat_D5_retaining_washer.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `DC8E2B704C06E2CF0457510EC302E42ED97225DAC50266C57EE3B43FDED8F05D` |
| [CP_FLB_Phi_BR_B_Flat_D5_thrust_shim.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FLB_Phi_BR_B_Flat_D5_thrust_shim.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `312DB21BE623EC2390F25CAAC4E388A1131107E4876BB2FA0034B2721EFA6F93` |
| [CP_FLB_Phi_BR_B_Flat_L1_output_flange.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FLB_Phi_BR_B_Flat_L1_output_flange.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `0233199266AD0880C31EF907980DE9662E38BD16100E565D1A77689C030490EA` |
| [CP_FLB_Phi_BR_B_Flat_L4_output_flange.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FLB_Phi_BR_B_Flat_L4_output_flange.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `613C7A9F152FF7C394245CAB866071C51E5363DF539C4C1F70AD38F60BCEDED0` |
| [CP_FLB_Phi_BR_B_J3_flush_shoulder_pin.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FLB_Phi_BR_B_J3_flush_shoulder_pin.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `678BE34B04E37E7D3BAE8D9169FE8E73B357F84BAA6A3E5C19C87F1B011114EF` |
| [CP_FLB_Phi_BR_B_retainer_circlip_envelope.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FLB_Phi_BR_B_retainer_circlip_envelope.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `8E2D44BD6239D1D08AF76290F64314981463D56E97C36AF4E7497FD1974493EB` |
| [CP_FLB_Phi_BR_B_retainer_washer.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FLB_Phi_BR_B_retainer_washer.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `64C05A858987446CDB6CB95F126CCA40C3D6C0FD365C3FF9087BD9AA9F1BCD47` |
| [CP_FLB_Phi_BR_joint_motor_Paraxis_B_reference.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FLB_Phi_BR_joint_motor_Paraxis_B_reference.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `7C095F8A801B569196F3C9662B8CE95276EAA760BBDF2FC62FE513368B31D6E8` |
| [CP_FLB_Phi_BR_L2_output2_direct.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FLB_Phi_BR_L2_output2_direct.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `515E50D305E48BE555A5CDE16D77E7F8FFA4550FC8A321CBD24C0D66B358AF45` |
| [CP_FLB_Phi_BR_L3_output3_direct.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_FLB_Phi_BR_L3_output3_direct.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `799726E717AA070B99B05C1579AC541DFA2D86F2C2CA9531E1A849527F24201E` |
| [CP_R2_FL_D_pin.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_R2_FL_D_pin.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `2309945A9F91211673C63B9D20E8BACDFB5D2B4E10FF04E29548F0C0527F796A` |
| [CP_R2_FL_DP.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_R2_FL_DP.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `2A8172BC4E9585296A2B7A3EF8A41B078E18FE7E73787FD3AB53D3535628E40B` |
| [CP_R2_FL_OD_fork.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_R2_FL_OD_fork.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `22353BAEBC2CDE5F0F18FE464BA6CBEC855E58BA93C746033753877F9B4A3929` |
| [CP_R2_FL_P_pin.SLDPRT](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/零件/CP_R2_FL_P_pin.SLDPRT>) | 历史球面机构源件/参考 | 与历史指纹一致 | `5D45732F508F60CE21A0237AD20B216CD27A1206D040E2BD2B4E4B60DC3812FF` |
| [AA2_Frozen_C_L_balanced_2_L_000_L_reduced.SLDASM](<../第六轮_O7P7-AA2工程裕量与实体交接/SolidWorks_AA2实体边界/AA2_Frozen_C_L_balanced_2_L_000_L_reduced.SLDASM>) | 历史 E0 单侧装配 | 与历史指纹一致 | `F7FBBE38EB2A04C839EB7A41A471DE90E16FD6AD96F950C62D2564CA31C1FA64` |
| [AA2_sole_frozen.SLDPRT](<../第六轮_O7P7-AA2工程裕量与实体交接/SolidWorks_AA2实体边界/Parts/AA2_sole_frozen.SLDPRT>) | 历史 E0 装配引用，按宿主逐件核对 | 本次实读 | `CC12FB5004E60611DAF3F221A38BE4FE1A7CE9104BA5A332A8FA592A4F62060F` |
| [AA2_sole_pedestal.SLDPRT](<../第六轮_O7P7-AA2工程裕量与实体交接/SolidWorks_AA2实体边界/Parts/AA2_sole_pedestal.SLDPRT>) | 历史 E0 装配引用，按宿主逐件核对 | 本次实读 | `7CB50A51417494E5BAB13B226FD32A5EBC98BEA3F6E05BE3F5BF0B1447FDEE08` |
| [AA2_carrier.SLDPRT](<../第六轮_O7P7-AA2工程裕量与实体交接/SolidWorks_AA2实体边界/Parts/AA2_carrier.SLDPRT>) | 历史 E0 装配引用，按宿主逐件核对 | 本次实读 | `B323D38D99774C356BA84E6756F30F7B857D1021B274104062D27220B2665497` |
| [AA2_upstream_seat.SLDPRT](<../第六轮_O7P7-AA2工程裕量与实体交接/SolidWorks_AA2实体边界/Parts/AA2_upstream_seat.SLDPRT>) | 历史 E0 装配引用，按宿主逐件核对 | 本次实读 | `ED98E45723F6000D5AD6A1523ABF357DEA90B3839CA9EC0E05A6F6934E13AB03` |
| [AA2_roll_pin.SLDPRT](<../第六轮_O7P7-AA2工程裕量与实体交接/SolidWorks_AA2实体边界/Parts/AA2_roll_pin.SLDPRT>) | 历史 E0 装配引用，按宿主逐件核对 | 本次实读 | `C23488C4698F60FFFFA62B5844D75D629A54F1BB9A13F4AA5724F9A5045DD979` |
| [AA2_pitch_pin.SLDPRT](<../第六轮_O7P7-AA2工程裕量与实体交接/SolidWorks_AA2实体边界/Parts/AA2_pitch_pin.SLDPRT>) | 历史 E0 装配引用，按宿主逐件核对 | 本次实读 | `F4A1D03F9263EF252A09860978DDEF3EC301A360AB1D68BA4E8F965EBE9257B5` |
| [AA2_roll_eye.SLDPRT](<../第六轮_O7P7-AA2工程裕量与实体交接/SolidWorks_AA2实体边界/Parts/AA2_roll_eye.SLDPRT>) | 历史 E0 装配引用，按宿主逐件核对 | 本次实读 | `98C00314020D6191C7DEDFE5F3643B2DD2D6F4E43F2E6F384D2FF13CD779CECE` |
| [AA2_pitch_eye.SLDPRT](<../第六轮_O7P7-AA2工程裕量与实体交接/SolidWorks_AA2实体边界/Parts/AA2_pitch_eye.SLDPRT>) | 历史 E0 装配引用，按宿主逐件核对 | 本次实读 | `58DD0DF418FD83AA3F4875B79A6E1F8DBD15E9CD75B0023860C1EDC567D1FB24` |
| [AA2_reduced_roll.SLDPRT](<../第六轮_O7P7-AA2工程裕量与实体交接/SolidWorks_AA2实体边界/Parts/AA2_reduced_roll.SLDPRT>) | 历史 E0 装配引用，按宿主逐件核对 | 本次实读 | `FF3EDA59902FE4195DF322BC3E928FA50E8697DEED10C15CD40F4BFC96D0BA44` |
| [AA2_wires_roll.SLDPRT](<../第六轮_O7P7-AA2工程裕量与实体交接/SolidWorks_AA2实体边界/Parts/AA2_wires_roll.SLDPRT>) | 历史 E0 装配引用，按宿主逐件核对 | 本次实读 | `4D2AA03CD78D8C988BB70C7F8672672FC0C8E8FBBB828FDF9FF660D54055B9DA` |
| [AA2_reduced_pitch.SLDPRT](<../第六轮_O7P7-AA2工程裕量与实体交接/SolidWorks_AA2实体边界/Parts/AA2_reduced_pitch.SLDPRT>) | 历史 E0 装配引用，按宿主逐件核对 | 本次实读 | `1495CC96B0DECC2AEB4BE3D3286294ABE4889CA8218AFC05E0FA382497EBCA48` |
| [AA2_wires_pitch.SLDPRT](<../第六轮_O7P7-AA2工程裕量与实体交接/SolidWorks_AA2实体边界/Parts/AA2_wires_pitch.SLDPRT>) | 历史 E0 装配引用，按宿主逐件核对 | 本次实读 | `C95B8FE1B7311039F6F95CBE287A9A568F6DAED6418B7DA63E14A845BBC63184` |
| [AA2_CPE.SLDPRT](<../第六轮_O7P7-AA2工程裕量与实体交接/SolidWorks_AA2实体边界/Parts/AA2_CPE.SLDPRT>) | 历史 E0 装配引用，按宿主逐件核对 | 本次实读 | `A8359B4EED472A4299D731EAD7623D372D5913B2E7EC761011D02D4C0018A3E8` |
| [AA2_DP.SLDPRT](<../第六轮_O7P7-AA2工程裕量与实体交接/SolidWorks_AA2实体边界/Parts/AA2_DP.SLDPRT>) | 历史 E0 装配引用，按宿主逐件核对 | 本次实读 | `CFE110C93D8654513E0E27A961BA34B1A3B7B48BA9B2D7ED36A8FD706BA4192E` |
| [AA2_main_tire.SLDPRT](<../第六轮_O7P7-AA2工程裕量与实体交接/SolidWorks_AA2实体边界/Parts/AA2_main_tire.SLDPRT>) | 历史 E0 装配引用，按宿主逐件核对 | 本次实读 | `291FD7BEF7A2737D1C2025ED85E6B4E195EC4230E4A9FD0EE8CD3C67F099AF95` |
| [AA2_aux_rotor.SLDPRT](<../第六轮_O7P7-AA2工程裕量与实体交接/SolidWorks_AA2实体边界/Parts/AA2_aux_rotor.SLDPRT>) | 历史 E0 装配引用，按宿主逐件核对 | 本次实读 | `22FC823AD3EE5C3BA76BE9B0BB3A3F7B5F2CE68240D61484A02C92B3A2EEC392` |
| [AA2_aux_pin.SLDPRT](<../第六轮_O7P7-AA2工程裕量与实体交接/SolidWorks_AA2实体边界/Parts/AA2_aux_pin.SLDPRT>) | 历史 E0 装配引用，按宿主逐件核对 | 本次实读 | `476AECE98350C2411E8706F34CF5A79E1CDA24DB9264A650D45BBB30CA8EF028` |
| [AA2_joint_C.SLDPRT](<../第六轮_O7P7-AA2工程裕量与实体交接/SolidWorks_AA2实体边界/Parts/AA2_joint_C.SLDPRT>) | 历史 E0 装配引用，按宿主逐件核对 | 本次实读 | `B86FBAD48211406D616BFF4A27B28CB0077DF3C1A8E05120CF69EFFA1E5B4D74` |
| [AA2_Frozen_C_L_balanced_2_L_000_R_reduced.SLDASM](<../第六轮_O7P7-AA2工程裕量与实体交接/SolidWorks_AA2实体边界/AA2_Frozen_C_L_balanced_2_L_000_R_reduced.SLDASM>) | 历史 E0 单侧装配 | 与历史指纹一致 | `0EF7E656FB5615C4FE2337860C13CA7A081FADEB32203043D370DF1BDA5CFFD8` |
| [共面版_SolidWorks原生包.zip](<../../../800mm站立筛选/E离地50mm/双球面5R_下部共面版/共面版_SolidWorks原生包.zip>) | 归档资源入口 | 本次实读 | `758953040A45BC6C8D2C3976AC22F0DAD738348A904DBB3E92C0DA9A58E56442` |
| [AA2_SolidWorks原生与复核资料.zip](<../第六轮_O7P7-AA2工程裕量与实体交接/SolidWorks_AA2实体边界/AA2_SolidWorks原生与复核资料.zip>) | 归档资源入口 | 本次实读 | `4272447907A6A1D43D99692B7677BCA0303DEF2A0C7CC9A8B208A4EED35AEFFD` |
| [P0_02_关节轴线.csv](<../第五轮_实体与载荷联合/SolidWorks/P0_02_关节轴线.csv>) | 归档资源入口 | 本次实读 | `D5C9312C04BB7AC648B78DEAC46B0BF320CA01A8A081D430042538B29E5F63E8` |
| [P0_02_关节安装面与质量.json](<../第五轮_实体与载荷联合/SolidWorks/P0_02_关节安装面与质量.json>) | 归档资源入口 | 本次实读 | `A64BEA30FC75B1A19E58E3C266D7D6319359D948B24D503D6CF8581B4657CE6E` |
| [B_冻结种子杆长与分支.csv](<../第六轮_CPE指定安装区高置同轴双驱动联合优化/B_冻结种子杆长与分支.csv>) | 归档资源入口 | 本次实读 | `E49A4B95D1C611A18C31CE356AA875D92D3B82C2F7A2FAC8AA836293EB5D3A76` |
| [A_安装模型.json](<../第六轮_CPE指定安装区高置同轴双驱动联合优化/A_安装模型.json>) | 归档资源入口 | 本次实读 | `D2B085A7E9FE7A5C6B9725473505528B75ACA991626A1F2260DA6CE514F5E229` |
| [AA2_实体边界机读.json](<../第六轮_O7P7-AA2工程裕量与实体交接/SolidWorks_AA2实体边界/AA2_实体边界机读.json>) | 归档资源入口 | 本次实读 | `F49A7A7421B443F6537C1B0A7461DD7AE60EF00C6ADBB38CA1E6DB71C4D3135B` |
| [P0_第五轮边界首批.md](<../第五轮_实体与载荷联合/SolidWorks/P0_第五轮边界首批.md>) | 归档资源入口 | 本次实读 | `2D5D794DC3D3483AA4A031491C75852BE1A81B9A16808BCB94DDC3FE2C9FEEBB` |
| [P0_既有原生证据与坐标对齐.json](<../第五轮_实体与载荷联合/SolidWorks/P0_既有原生证据与坐标对齐.json>) | 归档资源入口 | 本次实读 | `D456CFDF137161235D73EF164CB4CDA50211BB630B2149E3F0AA5F37B30784C1` |
| [A_双侧接口与装拆条件.md](<../第六轮_N16专用双驱动执行器设计需求反求/A_双侧接口与装拆条件.md>) | 归档资源入口 | 本次实读 | `338788BF92FBA059F4645C706FFCE6FFD7B97AC457F240F1F1A48B6D802E65A0` |
| [A_450横桥空间证据.json](<../第六轮_O7P7-N16整机800_450双向足轮切换_阶段III/A_450横桥空间证据.json>) | 归档资源入口 | 本次实读 | `E10AB941A09F74E7A6A271533C390543048AF5A249E6C7B9C635DDB048CCCD6F` |
| [CPE_G0_项目负责人确认.md](<../第六轮_CPE绿标单杆夹持面_负责人确认/CPE_G0_项目负责人确认.md>) | 归档资源入口 | 本次实读 | `7DE4694E113994591A277C0AD334D66D07E58A885DE6615AC3F01FD969D07547` |
