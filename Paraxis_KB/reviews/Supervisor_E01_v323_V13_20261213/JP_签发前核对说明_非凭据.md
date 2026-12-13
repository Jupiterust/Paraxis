# v3.2.3 / V1.3 独立新批次 · JP 签发前核对稿

2026-12-13 · 分析 Agent 1 编制 · 仅供核对，禁止把本页或草案当作已签原件。

JP 已在分析 Agent 1 会话中[同意独立新批次正式验证](JP_新批次决定原文.txt)。该条决定已登记。按送审版 07 和 19 §2，执行端还需要 JP 亲自核对同版并将本人原文和两项独立校验值直接发给数学 Agent。以下草案只供 JP 选用。数学 Agent 不得从核对稿自行取值代签。原目录 E:/Paraxis/first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_监督器独立专项_E0E1_v3.2.3_任务书送审，技术审核原件 [A1.txt](A1.txt)。

## JP 核对后可直接发送的八行

```text
JP / jupiterust 2026-12-13 本对话 JP_AUTHORIZE_E0_E1_ONCE
批准监督器 v3.2.3 / V1.3 按附件 18 独立新批 EMPTY31 一次，240 秒（E0 120、P01 36、P02 40、外围 44），独立计时。批准新根重做 P01 一次，通过并放行后 P02 一次。新目录 E:\Paraxis\Supervisor_E01_v323 和 C:\Users\TX\Paraxis_E01_v323。旧批封存，首错即停，禁止重试。
19=9e3c3dc471875348982f9cdd9a3497108e41a9eb5156a43bdcae29f11a35e75d
20=06ad8c806ed7d7c95d3da53e1df2130db6a3d3e90cd5d93fcde198be2102fc1b
04=7e8dcf40e443c4392374c425bf49389a9ca07c8d2bbbada80e1a8b15825c56f3
08=fea4f2d72ee2f4c84d208d7a253d3b3709537088477aa34d28fd39274a600cc3
RecordPin=b83528bbcd80f47a2d90effe45748be11fd04134269e544c1a865ce6491693c4
ProgramPin=7e8dcf40e443c4392374c425bf49389a9ca07c8d2bbbada80e1a8b15825c56f3
```

## 核对依据与字节约定

前六行按 UTF-8 无 BOM 编码，行间 LF，无末换行。后两行单独提供，保留八行原消息。若改动正文、日期、标点、路径或换行规则，须重新核对摘要。草案前六行 SHA-256 为 3ca72bc0370d84af91536a9ea4e3981065e09aa5a916e6b61f7e556a5297a486，实际 A1 原件 SHA-256 为 08362052f1ba9fbd812f64b79d8d029384ddf65f01aca7ab9a0cd8e51584b8f4。两者用途不同。待 JP 本人核定的记录按键递归排序，UTF-8 无 BOM、无空白分隔、无末换行，以下单行供复算。

```json
{"JP":"3ca72bc0370d84af91536a9ea4e3981065e09aa5a916e6b61f7e556a5297a486","decision":"JP_AUTHORIZE_E0_E1_ONCE","norm":"06ad8c806ed7d7c95d3da53e1df2130db6a3d3e90cd5d93fcde198be2102fc1b","policy":{"edition":"1.3","forbid":["robot","real_data","E2-E7","recovery","debug","injection","retry","alternative"],"lead":7,"phases":["E0","E1"],"project":"Paraxis-Supervisor-E01-v323","repeat":false,"seconds":[2450,240,120,120,44],"stop":"first_failure_or_P02","trees":2,"units":{"P01":[1,1,0,31,192,36],"P02":[1,1,1,31,193,40]}},"programs":"7e8dcf40e443c4392374c425bf49389a9ca07c8d2bbbada80e1a8b15825c56f3","review":"08362052f1ba9fbd812f64b79d8d029384ddf65f01aca7ab9a0cd8e51584b8f4","task":"9e3c3dc471875348982f9cdd9a3497108e41a9eb5156a43bdcae29f11a35e75d"}
```

程序策略取自冻结 authority.py，与 evidence.py 的独立策略核对一致。19、20、04、08 与包外回执及 A1 原文逐件核对。按附件 18，新旧批合计上限三根三树，旧 P01 已耗、旧 P02 封存。后续 1970 秒只是两批各暂扣 240 秒的规划示例。首错或 P02 后即停，不增加其他工程或数学额度。只有数学 Agent 收到 JP 本人签发并按 07 核定后，方可建立执行凭据和按 08 启动一次。未启用 JP_AUTH 或运行目录。
