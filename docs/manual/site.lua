-- Pandoc filter for the manual: a div `::: {.site name="..."}` holds the generic text (web
-- version). When the metadata `site-notes` names a Markdown file, the div of the same name in
-- that file replaces it (the version of a laboratory, kept outside the public repository).
local notes = {}

local function load_notes(path)
  local f = io.open(path, "r")
  if not f then
    io.stderr:write("site.lua: cannot read " .. path .. "\n")
    return
  end
  local doc = pandoc.read(f:read("a"), "markdown")
  f:close()
  for _, block in ipairs(doc.blocks) do
    if block.t == "Div" and block.classes:includes("site") and block.attributes.name then
      notes[block.attributes.name] = block.content
    end
  end
end

return {
  {
    Meta = function(meta)
      if meta["site-notes"] then
        load_notes(pandoc.utils.stringify(meta["site-notes"]))
      end
    end,
  },
  {
    Div = function(div)
      if not div.classes:includes("site") then
        return nil
      end
      local name = div.attributes.name
      local content = (name and notes[name]) or div.content
      if FORMAT:match("latex") then
        local blocks = {pandoc.RawBlock("latex", "\\begin{sitebox}")}
        for _, b in ipairs(content) do table.insert(blocks, b) end
        table.insert(blocks, pandoc.RawBlock("latex", "\\end{sitebox}"))
        return blocks
      end
      return pandoc.Div(content, pandoc.Attr("", {"site"}, {}))
    end,
  },
}
