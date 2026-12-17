#!/usr/bin/env node
// Project-local copy of the docx skill Node renderer, customized for this report:
// SimSun body + Times New Roman Latin, per-table column widths via [[widths:...]],
// independent numbering per ordered list, bold shaded table headers, page-number footer.
import fs from "node:fs";
import path from "node:path";
import { createRequire } from "node:module";

const require = createRequire(import.meta.url);
let docx;
try {
  docx = require("docx");
} catch {
  const { execSync } = require("node:child_process");
  const root = execSync("npm root -g").toString().trim();
  docx = require(path.join(root, "docx"));
}

const {
  Document, Packer, Paragraph, TextRun, Table, TableRow, TableCell,
  ImageRun, HeadingLevel, AlignmentType, BorderStyle, WidthType, ShadingType,
  LevelFormat, PageBreak, Footer, PageNumber,
} = docx;

const argv = process.argv.slice(2);
const positional = argv.filter((a) => !a.startsWith("--"));
const inputPath = positional[0];
const outputPath = positional[1];
if (!inputPath || !outputPath) {
  console.error("Usage: node render_docx.mjs input.md output.docx");
  process.exit(2);
}
const mdDir = path.dirname(path.resolve(inputPath));
const md = fs.readFileSync(inputPath, "utf8");

const baseFont = { ascii: "Times New Roman", eastAsia: "SimSun" };
const bodyParaProps = { spacing: { line: 360, lineRule: "auto", after: 120 }, indent: { firstLine: 480 } };
const PAGE_WIDTH = 9026; // A4 with 1-inch margins

function parseInline(text, size) {
  const runs = [];
  const re = /(\*\*([^*]+)\*\*|__([^_]+)__|\*([^*]+)\*|_([^_]+)_|`([^`]+)`|\[([^\]]+)\]\(([^)]+)\))/g;
  let last = 0, m;
  const push = (t, opts = {}) => {
    if (t) runs.push(new TextRun({ text: t, font: baseFont, ...(size ? { size } : {}), ...opts }));
  };
  while ((m = re.exec(text)) !== null) {
    push(text.slice(last, m.index));
    if (m[2] || m[3]) push(m[2] || m[3], { bold: true });
    else if (m[4] || m[5]) push(m[4] || m[5], { italics: true });
    else if (m[6]) runs.push(new TextRun({ text: m[6], font: { ascii: "Consolas", eastAsia: "SimSun" }, ...(size ? { size } : {}) }));
    else if (m[7]) push(`${m[7]} (${m[8]})`, { style: "Hyperlink" });
    last = re.lastIndex;
  }
  push(text.slice(last));
  return runs.length ? runs : [new TextRun({ text: "", font: baseFont })];
}

const headingLevels = [
  HeadingLevel.HEADING_1, HeadingLevel.HEADING_2, HeadingLevel.HEADING_3,
  HeadingLevel.HEADING_4, HeadingLevel.HEADING_5, HeadingLevel.HEADING_6,
];

function makeTable(headerCells, bodyRows, widthsIn) {
  const cols = headerCells.length;
  let colWidths;
  if (widthsIn && widthsIn.length === cols) {
    const total = widthsIn.reduce((a, b) => a + b, 0);
    colWidths = widthsIn.map((w) => Math.round((w / total) * PAGE_WIDTH));
    colWidths[cols - 1] = PAGE_WIDTH - colWidths.slice(0, cols - 1).reduce((a, b) => a + b, 0);
  } else {
    const colW = Math.floor(PAGE_WIDTH / cols);
    colWidths = Array(cols).fill(colW);
    colWidths[cols - 1] = PAGE_WIDTH - colW * (cols - 1);
  }
  const border = { style: BorderStyle.SINGLE, size: 1, color: "BFD4CB" };
  const borders = { top: border, bottom: border, left: border, right: border };
  const mkRow = (cells, header) =>
    new TableRow({
      cantSplit: true,
      tableHeader: header,
      children: cells.map((c, i) =>
        new TableCell({
          borders,
          width: { size: colWidths[i], type: WidthType.DXA },
          shading: header ? { fill: "D9E8E1", type: ShadingType.CLEAR } : undefined,
          margins: { top: 60, bottom: 60, left: 110, right: 110 },
          children: [new Paragraph({
            spacing: { line: 280, lineRule: "auto" },
            children: parseInline(header ? `**${c.trim()}**` : c.trim(), 21),
          })],
        })
      ),
    });
  return new Table({
    width: { size: PAGE_WIDTH, type: WidthType.DXA },
    columnWidths: colWidths,
    rows: [mkRow(headerCells, true), ...bodyRows.map((r) => mkRow(r, false))],
  });
}

const lines = md.split(/\r?\n/);
const children = [];
const numberingConfigs = [
  { reference: "ul",
    levels: [{ level: 0, format: LevelFormat.BULLET, text: "\u2022", alignment: AlignmentType.LEFT,
      style: { paragraph: { indent: { left: 720, hanging: 360 } } } }] },
];
let i = 0;
let pendingWidths = null;
let prevType = null;
let olCount = 0;
let olRef = null;

while (i < lines.length) {
  const line = lines[i];

  const wm = line.match(/^\[\[widths:([\d.,\s]+)\]\]\s*$/);
  if (wm) {
    pendingWidths = wm[1].split(",").map((x) => parseFloat(x.trim())).filter((x) => !isNaN(x));
    i++;
    continue;
  }

  if (/^```/.test(line)) {
    i++;
    const buf = [];
    while (i < lines.length && !/^```/.test(lines[i])) buf.push(lines[i++]);
    i++;
    for (const code of buf) {
      children.push(new Paragraph({
        shading: { type: ShadingType.CLEAR, fill: "F2F2F2" },
        children: [new TextRun({ text: code || " ", font: "Consolas", size: 20 })],
      }));
    }
    prevType = "code";
    continue;
  }

  if (/^\s*(-{3,}|\*{3,}|_{3,})\s*$/.test(line)) {
    children.push(new Paragraph({
      border: { bottom: { style: BorderStyle.SINGLE, size: 6, color: "999999", space: 1 } },
      children: [new TextRun("")],
    }));
    i++;
    prevType = "hr";
    continue;
  }

  const h = line.match(/^(#{1,6})\s+(.*)$/);
  if (h) {
    const lvl = h[1].length - 1;
    children.push(new Paragraph({
      heading: headingLevels[lvl],
      children: parseInline(h[2].trim()),
    }));
    i++;
    prevType = "h";
    continue;
  }

  if (/\|/.test(line) && i + 1 < lines.length && /^\s*\|?[-: |]+\|?\s*$/.test(lines[i + 1]) && /-/.test(lines[i + 1])) {
    const splitRow = (r) => r.replace(/^\s*\|/, "").replace(/\|\s*$/, "").split("|");
    const header = splitRow(line);
    i += 2;
    const body = [];
    while (i < lines.length && /\|/.test(lines[i]) && lines[i].trim() !== "") {
      body.push(splitRow(lines[i]));
      i++;
    }
    children.push(makeTable(header, body, pendingWidths));
    pendingWidths = null;
    children.push(new Paragraph({ spacing: { after: 60 }, children: [new TextRun("")] }));
    prevType = "table";
    continue;
  }

  const img = line.match(/^!\[([^\]]*)\]\(([^)]+)\)\s*$/);
  if (img) {
    const alt = img[1] || "image";
    let p = img[2].trim();
    if (!path.isAbsolute(p)) p = path.join(mdDir, p);
    if (fs.existsSync(p)) {
      const ext = path.extname(p).slice(1).toLowerCase().replace("jpeg", "jpg");
      const typeMap = { png: "png", jpg: "jpg", gif: "gif", bmp: "bmp", svg: "svg" };
      children.push(new Paragraph({
        alignment: AlignmentType.CENTER,
        children: [new ImageRun({
          type: typeMap[ext] || "png",
          data: fs.readFileSync(p),
          transformation: { width: 480, height: 320 },
          altText: { title: alt, description: alt, name: alt },
        })],
      }));
    }
    i++;
    prevType = "img";
    continue;
  }

  if (/^>\s?/.test(line)) {
    const text = line.replace(/^>\s?/, "");
    children.push(new Paragraph({
      indent: { left: 480 },
      border: { left: { style: BorderStyle.SINGLE, size: 12, color: "BFD4CB", space: 8 } },
      children: parseInline(text),
    }));
    i++;
    prevType = "quote";
    continue;
  }

  if (/^\s*[-*+]\s+/.test(line)) {
    const text = line.replace(/^\s*[-*+]\s+/, "");
    children.push(new Paragraph({
      numbering: { reference: "ul", level: 0 },
      spacing: { line: 360, lineRule: "auto", after: 60 },
      children: parseInline(text),
    }));
    i++;
    prevType = "ul";
    continue;
  }

  if (/^\s*\d+\.\s+/.test(line)) {
    if (prevType !== "ol") {
      olCount++;
      olRef = `ol${olCount}`;
      numberingConfigs.push({
        reference: olRef,
        levels: [{ level: 0, format: LevelFormat.DECIMAL, text: "%1.", alignment: AlignmentType.LEFT,
          style: { paragraph: { indent: { left: 720, hanging: 360 } } } }],
      });
    }
    const text = line.replace(/^\s*\d+\.\s+/, "");
    children.push(new Paragraph({
      numbering: { reference: olRef, level: 0 },
      spacing: { line: 360, lineRule: "auto", after: 60 },
      children: parseInline(text),
    }));
    i++;
    prevType = "ol";
    continue;
  }

  if (line.trim() === "") {
    i++;
    continue; // blank line does not reset prevType: lists may span blank lines
  }

  children.push(new Paragraph({ ...bodyParaProps, children: parseInline(line.trim()) }));
  i++;
  prevType = "p";
}

const headingRun = { font: baseFont };
const doc = new Document({
  styles: {
    default: { document: { run: { font: baseFont, size: 24 } } },
    paragraphStyles: [
      { id: "Heading1", name: "Heading 1", basedOn: "Normal", next: "Normal", quickFormat: true,
        run: { size: 32, bold: true, color: "000000", ...headingRun },
        paragraph: { spacing: { before: 240, after: 240 }, outlineLevel: 0 } },
      { id: "Heading2", name: "Heading 2", basedOn: "Normal", next: "Normal", quickFormat: true,
        run: { size: 28, bold: true, color: "000000", ...headingRun },
        paragraph: { spacing: { before: 220, after: 160 }, outlineLevel: 1 } },
      { id: "Heading3", name: "Heading 3", basedOn: "Normal", next: "Normal", quickFormat: true,
        run: { size: 26, bold: true, color: "000000", ...headingRun },
        paragraph: { spacing: { before: 160, after: 120 }, outlineLevel: 2 } },
    ],
  },
  numbering: { config: numberingConfigs },
  sections: [{
    properties: { page: { margin: { top: 1440, right: 1440, bottom: 1440, left: 1440 } } },
    footers: {
      default: new Footer({
        children: [new Paragraph({
          alignment: AlignmentType.CENTER,
          children: [new TextRun({ children: [PageNumber.CURRENT], font: baseFont, size: 18, color: "5A6B64" })],
        })],
      }),
    },
    children,
  }],
});

Packer.toBuffer(doc).then((buf) => {
  fs.writeFileSync(outputPath, buf);
  console.log(`OK: wrote ${outputPath}`);
}).catch((e) => {
  console.error("ERROR generating docx:", e.message);
  process.exit(1);
});