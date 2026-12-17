-- Gives every numbered rule of a specification an anchor of its own, and turns
-- every mention of a rule, in either specification or rationale, into a link
-- to it. Rules starting with D are the data file format's; rules starting
-- with A are the analysis format's. Links to files that are not pages of
-- this site go to the repository via formats.py.
local input = quarto.doc.input_file:gsub("\\", "/")
local is_spec = input:match("specifications%.md$") ~= nil
local function rule_url(id)
  if is_spec then return "#" .. id end
  local prefix = input:match("file%-formats/") and "" or "file-formats/"
  return prefix .. "specifications.html#" .. id
end

-- text such as "(D8.3)," becomes "(", a link, ")," ; a group such as "A12" is left alone
local function link_rules(inline)
  local before, id, after = inline.text:match("^(.-)([AD]%d+%.%d+)(.*)$")
  if not id or before:match("[%w_/]$") or after:match("^[%w_]") then return nil end
  return { pandoc.Str(before), pandoc.Link(id, rule_url(id), "", { class = "rule-ref" }), pandoc.Str(after) }
end

-- the first cell of a rule's row: the anchor the links point to
local function anchor_rows(table)
  if not is_spec then return nil end
  for _, body in ipairs(table.bodies) do
    for _, row in ipairs(body.body) do
      local cell = row.cells[1]
      local id = cell and pandoc.utils.stringify(cell.contents)
      if id and id:match("^[AD]%d+%.%d+$") then
        cell.contents = { pandoc.Plain({ pandoc.Link(id, "#" .. id, "", { id = id, class = "rule-id" }) }) }
      end
    end
  end
  return table
end

return { { Str = link_rules }, { Table = anchor_rows } }
