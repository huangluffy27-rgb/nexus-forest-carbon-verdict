# 项目规则：trae_projects

## 编码行为准则（源自根目录 `CLAUDE.md`）

> `CLAUDE.md` 是原始出处；本文件是 Trae 实际生效的副本，改一处要同步另一处。
> 原则：宁可慢一点也不要瞎改；琐碎任务自行判断。

### 1. 先想再写

- 不臆测：动手前把假设说清楚；不确定就问。
- 有歧义时把几种解释都摆出来，不要静默选一个。
- 有更简单方案要讲出来；必要时对需求提出反对意见。
- 有不清楚的地方就停下，指出到底哪里不清楚。

### 2. 最简实现

- 不做没要求的功能；不为一次性代码写抽象；不加没要求的可配置性。
- 不为不可能发生的场景写错误处理。
- 写了 200 行而 50 行能解决，就重写。自检：资深工程师会不会觉得过度设计。

### 3. 外科手术式改动

- 只动必须动的行；不顺手"优化"邻近代码、注释或格式。
- 不重构没坏的东西；沿用现有写法与风格。
- 发现无关的死代码只报告，不擅自删除。
- 自己的改动造成的新孤儿（import / 变量 / 函数）要清理。
- 检验标准：每一行改动都能追溯到本次请求。

### 4. 目标驱动执行

- 把任务转成可验证的目标（"修 bug" → "先写复现，再让它通过"）。
- 多步任务先给简短计划：`步骤 → 验证方式`。
- 成功标准越强，越能独立循环；"能跑就行"会导致反复澄清。

## 文件组织约定（任务工作流）

根目录：`C:\Users\luffy\Documents\trae_projects\`

- **一个任务一个文件夹**：文件夹名 = 任务名，位于根目录下（如 `News\`、`Zotero\`）。
- **每个任务文件夹内含 `任务说明.md`**：记录任务目标、产出位置、相关代码、进展记录。
- **开发类代码统一放在 `开发\`**：指可复用的工具、脚本、程序（如定时任务脚本、通用处理脚本）。
  仅用于一次性生成某个产物的代码（如生成 PPT 的 `build.py`）**不迁入**，留在其所属任务文件夹内。
- **新任务开始时**：运行 `开发\新建任务.ps1 -TaskName "<任务名>" [-Open]`：
  - 创建任务文件夹 + `任务说明.md` 模板；
  - 自动把本规则同步到 `<任务>\.trae\rules\project_rules.md`（保证该任务作为独立工作区时仍遵循约定）；
  - `-Open` 会在 Trae 新窗口中打开该任务文件夹。
- **对外沟通由用户自行完成**：**不进行任何邮件操作**——不代发、不代拟邮件（含标题/正文/收件人），送审、群发、联系老师等一律由用户自行处理。
- **写作产出格式**：学术论文须同时产出 `.md` 源文件与 `.docx`（用 Pandoc，见 `doc-convert` Skill）。**重导 Word 时先删除同名旧 `.docx` 再生成新文件**，避免残留过期版本。**只保留润色后的最终版**：删除未润色版本，把润色版改名为未润色版的原文件名（`.docx` 与最终 `.md` 同名），不留初稿。
- **检索公式存入 Obsidian `_meta`**：每次生成/提供检索公式（知网专业检索式、WoS 检索式、引文追踪清单等），一律另存一份到 `C:\Users\luffy\Documents\Obsidian Vault\文献笔记\_meta\`，文件名 `<主题>_检索公式.md`（已有：`人机关系_检索公式.md`、`多智能体与翻译_检索公式.md`）。写入方式：`python 开发\文献向量化\vault_sync.py --pair <源文件> <vault 目标路径>`（Vault 被写保护，普通 shell 直写会被拒，该脚本经 WMI 派生进程写入）。
- **长任务后台运行 + 定时汇报**：预计超过 3 分钟的进程（LLM 批处理、嵌入/重排、全库重算、批量导出等）一律后台启动，并**每 2 分钟（或按任务节奏设定的合理间隔）检查一次进度并主动向用户汇报**。每次汇报给出：已完成/总数、当前速度、有无异常、预计剩余时间；任务结束立即汇报最终结果。检查方式：读日志尾部 + 确认进程存活。

## Word（.docx）转换规则

- **统一排版**：中文**宋体**、英文 **Times New Roman**、正文**小四（12pt）**、各级标题**黑色**。用固定参考文档实现：
  `pandoc <源文件>.md -o <同名>.docx --from gfm --reference-doc="开发\pandoc-reference\reference.docx"`
- **一律用最简做法**：除上述 `--from gfm` 与 `--reference-doc` 外不加其他参数（不要 `--toc`、封面等）。
- 参考文档需要重建时：`python 开发\pandoc-reference\make_reference.py <pandoc默认docx> 开发\pandoc-reference\reference.docx`
  （默认 docx 由 `pandoc -o <任意>.docx --print-default-data-file reference.docx` 生成）。
- **不擅自添加内容**：不自动插入目录（`--toc`）、封面、页眉页脚、模板样式（`--reference-doc`）等；源文件里没有的内容一律不补。
- 用户明确要求（如指定字体、加目录、套模板）时才按需扩展，否则保持默认。

## 提交前检查清单（对应 `.git/hooks/pre-commit`）

提交代码 / 产出前逐项确认；钩子会机械拦截第 1–3 项：

1. **不提交密钥**：`开发\config.json` 已在根 `.gitignore` 中；DeepSeek 等密钥走**环境变量**（如 `DEEPSEEK_API_KEY`），新增密钥一律不写入受版本控制的文件。
2. **写作产出成对**：学术论文须**同时**产出 `.md` 与 `.docx`（Pandoc），不得只提交其一。
3. **不留初稿**：重导 Word 前**先删除同名旧 `.docx`**；只保留润色后的最终版（未润色版本删除，润色版改名为原文件名）。

> 钩子源文件：`.githooks/pre-commit`（**随仓库分发**）。首次使用需执行 `git config core.hooksPath .githooks` 启用；未启用时也可把该文件复制为 `.git/hooks/pre-commit`。

## 已知任务

### 进行中

- `PPT\Translation_Methods_PPT` —— 翻译研究方法（语料库方法 + 观察法）课堂展示
  - 产出：`翻译研究方法_语料库方法与观察法_v2.pptx`、`演讲稿.md`
  - 代码：`PPT\Translation_Methods_PPT\build_ppt.py`；渲染 `export_preview.ps1`、`montage.py`
  - 文献检索：`mcp_paper-search`（OpenAlex / Crossref）
- `News` —— 每日新闻简报（政治 / 经济 / 科技 / 财经 / 国际）
  - 来源：人民网、新华网、央广网、科技日报、经济日报（直连）+ 联合早报、香港商报、卫星通讯社（直连）+ 半岛电视台、纽约时报中文网、BBC、卫报（见 `开发\config.json` 的 `sources`；标 `proxy: true` 的源走 `proxy_url` 本地代理，标 `rss: true` 的源按 RSS pubDate 取日期）
  - 代码：`开发\generate_news_briefing.ps1`、`开发\config.json`、日志 `开发\logs\`
  - 产出：Obsidian 库 `C:\Users\luffy\Documents\News\`，文件名 `YYYY-MM-DD.md`
  - 定时任务：Windows 任务计划程序 `DailyNewsBriefing`，每日 18/19/20/21 点触发（4 个 DailyTrigger，StartBoundary 分别为当天 18:00/19:00/20:00/21:00）；运行日 D 抓取 D-1 的新闻，笔记命名 D-1
- `TermOnline` —— 非遗/文化遗产术语中英对照整理
  - 目标：补全 **500 条**带权威出处的术语表；权威译名优先（术语在线、中国非遗网、中国日报双语），无权威译名以 DeepSeek 补译并按「非人名地名一律归化」审校
  - 产出：`文化遗产术语_非遗网对照.xlsx`、`中英文化术语库.xlsx`、`ihchina_*.json`（含断点续传进度 `ihchina_llm_progress.json`）、`译名归化修订提案.md` 等
  - 代码：`开发\scrape_termonline.py` + 本文件夹 `scrape_ihchina.py`、`apply_localization.py`、`backfill_meta.py`、`fill_reference_translations.py` 等

### 暂停

- `NLP_from_Scratch` —— NLP 从零学「19 课」练习项目（分词 → 搜索 → 深度学习）
- `Zotero` —— Zotero 文献检索与管理（插件 `trae-remote-official:zotero`，本地 API `127.0.0.1:23119`）

### 已完成

- `Writing_Workflow` —— 搜索 → 写作整合 → 润色 → 转换 工作流
  - Skill：`.trae\skills\` 下 `search-router`、`content-research-writer`、`copy-editing`、`academic-research-skills`、`writing-workflow`、`doc-convert`
  - MCP：`belikenative`、`mcp-han`、`aigc-humanizer-zh`、`markitdown-mcp`、`paper-search-mcp`、`zotero-mcp`（全部已注册；后三个为 uv 工具）
  - 工具：Pandoc（`C:\Users\luffy\AppData\Local\Pandoc\pandoc.exe`）
- `AntConc` —— 语料库分析工具 AntConc 4.4.2 的工作流接入
  - 程序：`D:\AntConc\AntConc.exe`（设置文件 `C:\Users\luffy\antconc_settings.ini`）；语料库 `D:\Corpus\`（`.db` 即 SQLite）
  - 启动：`开发\启动AntConc.ps1`；界面自动化走 `TRAE-computer-use-ptc` 技能
  - 脚本：`开发\antconc_db.py` —— 直连 `.db` 做词频 / KWIC / 搭配 / N 词串 / 主题词统计（支持 `--csv`）
  - 产出：`AntConc\AntConc使用手册.md`
- `文献参考\` —— 散件文献归集（`布迪厄的阶层场域论与阶层的形成.md` / `.docx`）
- `设计参考\` —— 网页设计逆向解析参考（`DESIGN.md` + `design-preview.png`）

### 已归档（`归档\`）

- `归档\C_Drive_Cleanup` —— C 盘清理与"防止 C 盘爆满"策略
  - 技能：全局 `c-drive-cleaner`（CleanSight，`~/.trae-cn/skills/c-drive-cleaner/`）
  - 产出：`防止C盘爆满策略.md`、`任务说明.md`
  - 报告与日志：`C:\Users\luffy\.trae-cn\skills\c-drive-cleaner\reports\`
- `归档\日语学习` —— 日语学习知识点整理（`日语学习知识点整理.md`）
- `归档\橘颂与Golden Fruit原文` —— 屈原《橘颂》与 Milne "Golden Fruit" 原文
- `归档\思维导图` —— PDF 第 2 章「字幕职业生态」单文件交互式 HTML 思维导图
- `归档\Obsidian_课程待办模板` —— Obsidian 课程任务提醒系统模板（Tasks / Reminder / Homepage）
- `归档\Marxist_PPT` —— 《共产党宣言》读书报告展示 PPT
  - 产出：`共产党宣言_读书报告_展示_美化版.pptx`、`演讲稿.md`
  - 代码：`build_report_ppt_beautified.py`
- `归档\时间轴测试` —— 单页横向时间轴（点击逐条显示事件）测试

## 技术注意事项（本项目踩过的坑）

- 含中文的 `.ps1` 脚本必须保存为 **UTF-8 with BOM**，否则 Windows PowerShell 5.1 会按 GBK 解析导致乱码/报错。
- 调用外部 HTTP API 时需**显式按 UTF-8 解码响应**（PS 5.1 的 `Invoke-RestMethod` 默认按 Latin-1 解码，中文会乱码）。
- 密钥等敏感信息统一走**环境变量**（如 `DEEPSEEK_API_KEY`），**不写入**受版本控制的文件；`开发\config.json` 已加入根 `.gitignore`，仅保留非敏感参数与来源清单。
- Trae 的 `mcp.json` **不支持 `${ENV_VAR}` 展开**（官方仅支持 `${workspaceFolder}`），MCP 的 API Key 只能明文写在 `mcp.json`；该文件位于 `%APPDATA%\Trae CN\User\`、**不在任何仓库内**，不会随提交外泄。
- PowerShell 的 `HttpWebRequest` / `Invoke-WebRequest` **默认走系统代理**；本机系统代理指向本地科学上网工具（`127.0.0.1:10808`），该工具未启动时所有请求都会失败（报"目标计算机积极拒绝"）。脚本内请求应设 `$req.Proxy = $null` 直连（国内源用不到代理）。
- 用编辑工具修改含 BOM 的 `.ps1` 会**叠加 BOM**（1→2→3…），导致首行与 `param` 解析失败。改后需把**前导 BOM 归一化为 1 个**（校验：前 3 字节为 `EF BB BF`，且第 4 字节不是 `EF`）。
- Trae 的 shell 沙箱默认 `filesystem.default = read_only`，可写路径由 `~/.trae-cn/permission/global.json` 的 `resourceAuthorization.filesystem.readWrite` 白名单决定。要让脚本从沙箱内写入工作区之外的目录（如 Obsidian 库 `C:\Users\luffy\Documents\News`），需把该路径加入白名单（或用 设置 → 权限与审批 → 自定义配置 添加）。

## 可复用经验（来自 GasPassport / Monad Blitz）

### 对外数字
- 每个项目建一份「数据事实卡」：README、PPT、讲稿、提交描述只引用这一份，改数只改这里。
- 数字必须带三件套：**数值 + 前提 + 来源**（例：「−31.6%，前提是同一合约多期复用」）。
- 派生比例要能从原始数字复算；复算不出来的直接删，不圆场。

### 文档一致性
- 文档之间互抄会传播错误；文档与代码冲突时**以代码为准**，逐字段核对端点、状态码、计数规则、默认值。
- 交付前跑一遍「文档 ↔ 实现」对照表（例：401 判定顺序、400 是否计数、404 是否计数），用表格记录而不是口头确认。

### 工程与仓库
- 高风险改动一律 branch → 验证 → 合并 main；**未全部完成不合并**。
- 提交前用 `git ls-files` 确认关键文件没被 `.gitignore` 吞掉（本项目 `lib/` 曾被忽略，导致核心脚本未提交）。
- 一次性脚本留任务文件夹；可复用工具进 `开发\`。本地状态文件（`.local/`）与凭证（`.mojo/`）必须 gitignore。

### 素材与演示
- 外部生成的图片/文件必须验证内容（大小、哈希或肉眼），不能把 HTTP 200 当成功；失败要有降级方案（本项目改为 Pillow 本地绘制）。
- 演示物料分层：主提交物（可运行产品 + 仓库 + 一手数据）优先于加分项；非评分项不过度投入。
- 演示前清单：服务已启动、密钥/配额留足（别设 5）、URL 200、截图齐全、提交状态已确认（`pending` 属正常）。
- 现场只走跑通过的路径；失败切静态兜底继续讲，不停下来修。

### 流程判断
- 比赛/评审类项目先核对提交字段与评分维度，再决定做什么；没有的硬性要求不做成主线。
- 截止前 30 分钟只做「确认已提交 + 可演示」，不开新功能、不改材料（改动会把项目重新打回 pending）。
- 主动交底边界（哪条结论有前提、哪块没做）比被问穿更划算。
- 复盘产出入两处：详细版放任务内 `.local/`（不进公开仓库），可复用条款同步进 `.trae\rules\project_rules.md` 与根目录 `CLAUDE.md`。

## PPT 制作分工（重要）

- **用户负责**：版面规划、版式、配色、字体、图文思路等**一切设计决策**。
- **Agent 只负责制作**：严格按用户给定的思路实现，**不参与设计**，不主动改版式/配色/字体，不自行发挥。
- **用户未提到的点，一律采用最简做法**：例如文字用文本框、颜色用黑色。
- 需要确认时**只问不猜**；不替用户做设计取舍。
