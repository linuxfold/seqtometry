# Seqtometry Studio

A standalone desktop app for scoring gene signatures and gating single cells in expression data. Start with raw 10x counts, a cell-by-gene CSV or TSV, or a saved Studio project. The desktop app, command line and MCP server use the same scoring engine.

## Install with your agent

Give your local coding agent this prompt:

> Install Seqtometry Studio for me from https://github.com/linuxfold/seqtometry on the main branch. Follow INSTALL.md for my operating system, build the desktop app, and verify the installed app and its agent interface. Tell me where the app is and which commit you installed.

[Installation guide](INSTALL.md) · [Desktop workflows](crates/seqtometry-studio/README.md) · [Agent and MCP interface](crates/seqtometry-studio/AGENT_API.md)

## Work with a sample

1. Use **File → Open samples…** for prepared matrices and projects, or **File → Open 10x folder…** to configure QC, normalization and MAGIC. **Help → Open example cells** opens a sample immediately.
2. Select signatures on the graph axes. Draw a gate, name it, and select it in the sample tree to analyze its cells. The tree reports cell counts and the percentage of the immediate parent.
3. Choose **3D** beside the population name to rotate three signature scores. Draw a rectangle or polygon directly on the cloud, optionally limit its depth, then name and save the gate. Switch back to **2D** to see the original axes. Save a self-contained `.seqstudio` project to return to the population later or share it with an agent.

The included signature bank carries its own source and licensing information. [Data and software notices](crates/seqtometry-studio/assets/NOTICE.txt)
