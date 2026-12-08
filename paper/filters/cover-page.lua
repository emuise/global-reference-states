--[[
cover-page.lua: builds the manuscript front matter from the YAML header,
the same way for PDF and Word.

  Page 1  cover page: title, running head, authors with numbered
          affiliations, corresponding author, word counts from
          count-words.lua (no line numbers)
  Page 2  abstract and keywords (line numbers start here)
  Page 3  main text

Quarto's own title block is switched off: title, author and abstract are
removed from the metadata once they have been placed on the cover page.

Runs after Quarto's own filters ("at: post-quarto" in the YAML header),
because only then are the authors and affiliations normalised into
`by-author` and `by-affiliation`, with affiliation numbers assigned.
]]

local stringify = pandoc.utils.stringify
local is_latex = quarto.doc.is_format("latex")
local is_docx  = quarto.doc.is_format("docx")

-- Helpers -------------------------------------------------------------------

local function page_break()
  if is_latex then
    return pandoc.RawBlock("latex", "\\clearpage")
  elseif is_docx then
    return pandoc.RawBlock("openxml", '<w:p><w:r><w:br w:type="page"/></w:r></w:p>')
  end
  return pandoc.HorizontalRule()
end

-- A cover-page paragraph. In Word it uses the "Cover Text" / "Cover Title"
-- styles of the reference document (which switch off line numbers).
local function cover_para(inlines, style)
  style = style or "Cover Text"
  if is_docx then
    return pandoc.Div(pandoc.Para(inlines), { ["custom-style"] = style })
  end
  if is_latex then
    local content = pandoc.Inlines({ pandoc.RawInline("latex", "\\noindent ") })
    content:extend(inlines)
    return pandoc.Para(content)
  end
  return pandoc.Para(inlines)
end

local function cover_title(inlines)
  if is_latex then
    local content = pandoc.Inlines({ pandoc.RawInline("latex", "{\\centering\\LARGE\\bfseries ") })
    content:extend(inlines)
    content:insert(pandoc.RawInline("latex", "\\par}\\vspace{2\\baselineskip}"))
    return pandoc.Para(content)
  end
  return cover_para(inlines, "Cover Title")
end

-- "label: value" with the label in bold
local function labelled(label, value_inlines)
  local content = pandoc.Inlines({ pandoc.Strong(pandoc.Str(label)), pandoc.Space() })
  content:extend(value_inlines)
  return content
end

local function as_blocks(x)
  if pandoc.utils.type(x) == "Inlines" then return pandoc.Blocks({ pandoc.Para(x) }) end
  return pandoc.Blocks(x)
end

local function is_true(x)
  return x ~= nil and stringify(x) == "true"
end

-- Cover page ----------------------------------------------------------------

local function author_line(authors)
  local line = pandoc.Inlines({})
  for i, a in ipairs(authors) do
    if i > 1 then line:extend({ pandoc.Str(","), pandoc.Space() }) end
    line:insert(pandoc.Str(stringify(a.name.literal)))

    local marks = {}
    for _, aff in ipairs(a.affiliations or {}) do
      table.insert(marks, stringify(aff.number))
    end
    local mark = table.concat(marks, ",")
    if a.attributes and is_true(a.attributes.corresponding) then mark = mark .. "*" end
    if mark ~= "" then line:insert(pandoc.Superscript(pandoc.Str(mark))) end
  end
  return line
end

local function affiliation_text(aff)
  local parts = {}
  for _, field in ipairs({ "department", "name", "address", "city", "region", "postal-code", "country" }) do
    if aff[field] then table.insert(parts, stringify(aff[field])) end
  end
  return table.concat(parts, ", ")
end

local function cover_page(meta)
  local blocks = pandoc.Blocks({})
  local authors = meta["by-author"] or pandoc.List()
  local affiliations = meta["by-affiliation"] or pandoc.List()

  if meta.title then blocks:insert(cover_title(meta.title)) end
  if meta.subtitle then blocks:insert(cover_para(meta.subtitle)) end
  if meta["running-head"] then
    blocks:insert(cover_para(labelled("Running head:", { pandoc.Str(stringify(meta["running-head"])) })))
  end
  if meta["article-type"] then
    blocks:insert(cover_para(labelled("Article type:", { pandoc.Str(stringify(meta["article-type"])) })))
  end

  if #authors > 0 then blocks:insert(cover_para(author_line(authors))) end

  for _, aff in ipairs(affiliations) do
    blocks:insert(cover_para({
      pandoc.Superscript(pandoc.Str(stringify(aff.number))),
      pandoc.Space(),
      pandoc.Str(affiliation_text(aff)),
    }))
  end

  -- Corresponding author(s), and ORCIDs
  for _, a in ipairs(authors) do
    if a.attributes and is_true(a.attributes.corresponding) then
      local text = stringify(a.name.literal)
      if a.email then text = text .. " (" .. stringify(a.email) .. ")" end
      blocks:insert(cover_para(labelled("*Corresponding author:", { pandoc.Str(text) })))
    end
  end
  local orcids = {}
  for _, a in ipairs(authors) do
    if a.orcid then table.insert(orcids, stringify(a.name.literal) .. ": " .. stringify(a.orcid)) end
  end
  if #orcids > 0 then
    blocks:insert(cover_para(labelled("ORCID:", { pandoc.Str(table.concat(orcids, "; ")) })))
  end

  -- Word, figure and table counts (from count-words.lua)
  local counts = meta["cover-counts"]
  if counts then
    blocks:insert(cover_para(labelled("Word count:", {
      pandoc.Str(string.format("abstract %s; main text %s (excluding references, figures and tables)",
                               stringify(counts.abstract), stringify(counts.main)))
    })))
    blocks:insert(cover_para(labelled("Figures:", {
      pandoc.Str(string.format("%s; Tables: %s", stringify(counts.figures), stringify(counts.tables)))
    })))
  end

  -- Free-form extra cover-page lines from the YAML (e.g. funding, statements)
  for _, item in ipairs(meta["cover-notes"] or {}) do
    blocks:insert(cover_para(item))
  end

  return blocks
end

-- Abstract page ---------------------------------------------------------------

local function abstract_page(meta)
  local blocks = pandoc.Blocks({})
  if meta.abstract then
    blocks:insert(pandoc.Header(1, "Abstract", pandoc.Attr("abstract", { "unnumbered" })))
    blocks:extend(as_blocks(meta.abstract))
  end
  if meta.keywords then
    local words = {}
    for _, k in ipairs(meta.keywords) do table.insert(words, stringify(k)) end
    blocks:insert(pandoc.Para(labelled("Keywords:", { pandoc.Str(table.concat(words, ", ")) })))
  end
  return blocks
end

-- Assemble --------------------------------------------------------------------

function Pandoc(doc)
  local meta = doc.meta

  local front = cover_page(meta)
  if is_latex then
    front:insert(1, pandoc.RawBlock("latex", "\\thispagestyle{empty}\\begin{onehalfspace}"))
    front:insert(pandoc.RawBlock("latex", "\\end{onehalfspace}"))
  end
  front:insert(page_break())
  if is_latex then front:insert(pandoc.RawBlock("latex", "\\linenumbers")) end
  local abstract = abstract_page(meta)
  if #abstract > 0 then
    front:extend(abstract)
    front:insert(page_break())
  end

  -- Keep the title and authors in the PDF properties, then turn off the
  -- default title block (it would repeat what is on the cover page).
  local names = {}
  for _, a in ipairs(meta["by-author"] or {}) do table.insert(names, stringify(a.name.literal)) end
  if meta.title then meta["title-meta"] = pandoc.MetaString(stringify(meta.title)) end
  meta["author-meta"] = pandoc.MetaString(table.concat(names, ", "))
  for _, key in ipairs({ "title", "subtitle", "author", "authors", "by-author", "date", "abstract", "cover-counts" }) do
    meta[key] = nil
  end

  front:extend(doc.blocks)
  return pandoc.Pandoc(front, meta)
end
