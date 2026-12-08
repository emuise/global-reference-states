--[[
count-words.lua: counts words, figures and tables for the cover page.

Runs before Quarto's own filters ("at: pre-ast" in the YAML header), while
figures and tables still carry their cross-reference ids (fig-..., tbl-...).
The counts are stored in the metadata as `cover-counts`, which
cover-page.lua reads later.

  abstract   words in the abstract
  main       words in the body, excluding references, figures and tables
             (with their captions) and code. Each citation counts as one word.
  figures    number of fig-... ids
  tables     number of tbl-... ids
]]

local stringify = pandoc.utils.stringify

local function count_words(blocks)
  local n = 0
  pandoc.Div(blocks):walk({
    Str = function(s) if s.text:match("[%w]") then n = n + 1 end end,
    Cite = function(c) n = n + 1; return {} end,   -- a citation is one word
  })
  return n
end

local function is_float(id)
  return id:match("^fig%-") or id:match("^tbl%-")
end

function Pandoc(doc)
  local figs, tbls = {}, {}
  local function note(id)
    if id:match("^fig%-") then figs[id] = true end
    if id:match("^tbl%-") then tbls[id] = true end
  end
  pandoc.Div(doc.blocks):walk({
    Div = function(d) note(d.identifier) end,
    Figure = function(f) note(f.identifier) end,
    Table = function(t)
      note(t.identifier)
      -- At this stage a markdown table's id is still text in its caption:
      -- ": Caption text {#tbl-name}"
      local id = stringify(t.caption.long):match("{#(tbl%-[^%s}]+)")
      if id then note(id) end
    end,
    Image = function(i) note(i.identifier) end,
  })

  local main = doc.blocks:walk({
    Div = function(d) if d.identifier == "refs" or is_float(d.identifier) then return {} end end,
    Figure = function() return {} end,
    Table = function() return {} end,
    Image = function() return {} end,
    CodeBlock = function() return {} end,
    RawBlock = function() return {} end,
  })

  local abstract = doc.meta.abstract
  local n_abstract = 0
  if abstract then
    if pandoc.utils.type(abstract) == "Inlines" then abstract = pandoc.Blocks({ pandoc.Para(abstract) }) end
    n_abstract = count_words(abstract)
  end

  local function size(t) local n = 0; for _ in pairs(t) do n = n + 1 end; return n end
  doc.meta["cover-counts"] = pandoc.MetaMap({
    abstract = pandoc.MetaString(tostring(n_abstract)),
    main     = pandoc.MetaString(tostring(count_words(main))),
    figures  = pandoc.MetaString(tostring(size(figs))),
    tables   = pandoc.MetaString(tostring(size(tbls))),
  })
  return doc
end
